from __future__ import annotations

from collections import Counter
from dataclasses import dataclass, field
import json
from pathlib import Path
import sqlite3
from typing import Any, Optional

from rdkit import Chem, DataStructs

from app.chemistry import StandardizedMol, fp_from_bin, reaction_to_svg
from app.config import DB_PATH
from app.database import get_connection
from app.models import (
    ChemicalComponent,
    ConditionGroup,
    GroupByMode,
    ReactionConditions,
    ReactionHit,
    SearchFilters,
    SearchMode,
)
from app.reaction_classifier import (
    _COMPILED_RULES,
    classify_transformation,
    compute_reaction_diff_fp,
)


TIER_PRIORITY = {"exact": 0, "substructure": 1, "reaction_core": 2, "similarity": 3}


@dataclass
class ReactionIndex:
    db_path: Path
    mtime_ns: int
    file_size: int
    reactions: dict[str, dict[str, Any]] = field(default_factory=dict)
    # reaction_id -> list of unique molecule indices
    rxn_reactant_idxs: dict[str, list[int]] = field(default_factory=dict)
    rxn_product_idxs: dict[str, list[int]] = field(default_factory=dict)
    # Deduplicated molecule table for ultra-fast BulkTanimoto & Substructure matching
    unique_smiles: list[str] = field(default_factory=list)
    unique_fps: list[DataStructs.ExplicitBitVect] = field(default_factory=list)
    unique_mols: list[Optional[Chem.Mol]] = field(default_factory=list)
    # Exact-match inverted indexes
    reactant_ik: dict[str, set[str]] = field(default_factory=dict)
    reactant_ik14: dict[str, set[str]] = field(default_factory=dict)
    product_ik: dict[str, set[str]] = field(default_factory=dict)
    product_ik14: dict[str, set[str]] = field(default_factory=dict)
    # Lazy caches for Reaction Core classification & Reaction Difference Fingerprints
    rxn_class_map: Optional[dict[str, set[str]]] = None
    rxn_diff_fps: dict[str, Optional[DataStructs.UIntSparseIntVect]] = field(default_factory=dict)


_INDEX_CACHE: dict[str, ReactionIndex] = {}


def invalidate_index_cache(db_path: Optional[Path] = None) -> None:
    if db_path is None:
        _INDEX_CACHE.clear()
    else:
        _INDEX_CACHE.pop(str(db_path), None)


def _load_index(db_path: Path) -> ReactionIndex:
    key = str(db_path)
    if db_path.exists():
        st = db_path.stat()
        mtime_ns, file_size = st.st_mtime_ns, st.st_size
    else:
        mtime_ns, file_size = 0, 0

    cached = _INDEX_CACHE.get(key)
    if cached is not None and cached.mtime_ns == mtime_ns and cached.file_size == file_size:
        return cached

    idx = ReactionIndex(db_path=db_path, mtime_ns=mtime_ns, file_size=file_size)
    smi_to_uid: dict[str, int] = {}

    with get_connection(db_path) as conn:
        for row in conn.execute("SELECT * FROM reactions").fetchall():
            rid = row["id"]
            idx.reactions[rid] = {
                "id": rid,
                "dataset_name": row["dataset_name"],
                "reaction_smiles": row["reaction_smiles"],
                "reaction_type": row["reaction_type"],
                "catalysts": json.loads(row["catalysts_json"] or "[]"),
                "reagents": json.loads(row["reagents_json"] or "[]"),
                "solvents": json.loads(row["solvents_json"] or "[]"),
                "temperature_c": row["temperature_c"],
                "time_h": row["time_h"],
                "atmosphere": row["atmosphere"],
                "yield_pct": row["yield_pct"],
                "source_type": row["source_type"],
                "source_id": row["source_id"],
                "procedure_text": row["procedure_text"],
            }

        for p in conn.execute(
            "SELECT reaction_id, role, canonical_smiles, inchikey, inchikey_14, fp_bin FROM participants"
        ).fetchall():
            rid = p["reaction_id"]
            if rid not in idx.reactions:
                continue
            smi = p["canonical_smiles"]
            uid = smi_to_uid.get(smi)
            if uid is None:
                uid = len(idx.unique_smiles)
                smi_to_uid[smi] = uid
                idx.unique_smiles.append(smi)
                idx.unique_fps.append(fp_from_bin(p["fp_bin"]))
                idx.unique_mols.append(None)

            if p["role"] == "REACTANT":
                idx.rxn_reactant_idxs.setdefault(rid, []).append(uid)
                idx.reactant_ik.setdefault(p["inchikey"], set()).add(rid)
                idx.reactant_ik14.setdefault(p["inchikey_14"], set()).add(rid)
            else:
                idx.rxn_product_idxs.setdefault(rid, []).append(uid)
                idx.product_ik.setdefault(p["inchikey"], set()).add(rid)
                idx.product_ik14.setdefault(p["inchikey_14"], set()).add(rid)

    _INDEX_CACHE[key] = idx
    return idx


def _build_source_url(source_type: Optional[str], source_id: Optional[str]) -> Optional[str]:
    if not source_id:
        return None
    clean_id = source_id.strip()
    if source_type == "doi":
        return clean_id if clean_id.startswith("http") else f"https://doi.org/{clean_id}"
    if source_type == "patent":
        return f"https://patents.google.com/patent/{clean_id}"
    if source_type == "ord":
        return f"https://open-reaction-database.org/client/id/{clean_id}"
    return None


def _passes_filters(rxn: dict[str, Any], filters: Optional[SearchFilters]) -> bool:
    if filters is None:
        return True
    if filters.min_yield is not None:
        if rxn["yield_pct"] is None or rxn["yield_pct"] < filters.min_yield:
            return False
    if filters.max_temp_c is not None:
        if rxn["temperature_c"] is None or rxn["temperature_c"] > filters.max_temp_c:
            return False
    if filters.dataset:
        if filters.dataset.lower() not in (rxn["dataset_name"] or "").lower():
            return False
    if filters.solvent:
        q = filters.solvent.lower()
        if not any(
            q in (s.get("name") or "").lower() or q in (s.get("smiles") or "").lower()
            for s in rxn["solvents"]
        ):
            return False
    if filters.catalyst:
        q = filters.catalyst.lower()
        if not any(
            q in (c.get("name") or "").lower() or q in (c.get("smiles") or "").lower()
            for c in rxn["catalysts"]
        ):
            return False
    return True


def _dict_to_hit(
    rxn: dict[str, Any],
    reactants: list[str],
    products: list[str],
    *,
    match_tier: str,
    score: float,
    reactant_similarity: Optional[float],
    product_similarity: Optional[float],
    reaction_diff_similarity: Optional[float] = None,
    include_svg: bool,
) -> ReactionHit:
    conditions = ReactionConditions(
        catalysts=[ChemicalComponent(**c) for c in rxn["catalysts"]],
        reagents=[ChemicalComponent(**r) for r in rxn["reagents"]],
        solvents=[ChemicalComponent(**s) for s in rxn["solvents"]],
        temperature_c=rxn["temperature_c"],
        time_h=rxn["time_h"],
        atmosphere=rxn["atmosphere"],
    )
    svg = reaction_to_svg(reactants, products) if include_svg else None

    return ReactionHit(
        id=rxn["id"],
        dataset_name=rxn["dataset_name"],
        match_tier=match_tier,  # type: ignore[arg-type]
        score=round(score, 4),
        reactant_similarity=round(reactant_similarity, 4) if reactant_similarity is not None else None,
        product_similarity=round(product_similarity, 4) if product_similarity is not None else None,
        reaction_diff_similarity=(
            round(reaction_diff_similarity, 4) if reaction_diff_similarity is not None else None
        ),
        reaction_smiles=rxn["reaction_smiles"],
        reaction_type=rxn["reaction_type"],
        reactants=reactants,
        products=products,
        conditions=conditions,
        yield_pct=rxn["yield_pct"],
        source_type=rxn["source_type"],
        source_id=rxn["source_id"],
        source_url=_build_source_url(rxn["source_type"], rxn["source_id"]),
        procedure_text=rxn["procedure_text"],
        reaction_svg=svg,
    )


def _find_exact_ids(
    idx: ReactionIndex,
    query_reactants: list[StandardizedMol],
    query_products: list[StandardizedMol],
    ignore_stereo: bool,
) -> set[str]:
    r_map = idx.reactant_ik14 if ignore_stereo else idx.reactant_ik
    p_map = idx.product_ik14 if ignore_stereo else idx.product_ik
    candidate_sets: list[set[str]] = []

    for q in query_reactants:
        key = q.inchikey_14 if ignore_stereo else q.inchikey
        candidate_sets.append(r_map.get(key, set()))
    for q in query_products:
        key = q.inchikey_14 if ignore_stereo else q.inchikey
        candidate_sets.append(p_map.get(key, set()))

    if not candidate_sets:
        return set()
    return set.intersection(*candidate_sets)


def _compute_side_similarity(
    query_sim_arrays: list[list[float]],
    uid_list: list[int],
) -> float:
    if not query_sim_arrays or not uid_list:
        return 0.0
    total = 0.0
    for sim_arr in query_sim_arrays:
        best = max(sim_arr[uid] for uid in uid_list)
        total += best
    return total / len(query_sim_arrays)


def _matching_unique_uids_for_substructure(idx: ReactionIndex, qmol: Chem.Mol) -> set[int]:
    matched_uids: set[int] = set()
    for uid, smi in enumerate(idx.unique_smiles):
        tmol = idx.unique_mols[uid]
        if tmol is None:
            tmol = Chem.MolFromSmiles(smi)
            idx.unique_mols[uid] = tmol
        if tmol is not None and tmol.HasSubstructMatch(qmol):
            matched_uids.add(uid)
    return matched_uids


def _ensure_rxn_class_map(idx: ReactionIndex) -> dict[str, set[str]]:
    """Classify all indexed reactions by functional-group transformation using deduplicated SMARTS."""
    if idx.rxn_class_map is not None:
        return idx.rxn_class_map

    # Pre-match each SMARTS pattern once against unique_mols
    rule_uid_sets: list[tuple[str, list[set[int]], list[set[int]], list[set[int]]]] = []
    for name, r_pats, p_pats, abs_pats in _COMPILED_RULES:
        r_sets = [_matching_unique_uids_for_substructure(idx, pat) for pat in r_pats]
        p_sets = [_matching_unique_uids_for_substructure(idx, pat) for pat in p_pats]
        abs_sets = [_matching_unique_uids_for_substructure(idx, pat) for pat in abs_pats]
        rule_uid_sets.append((name, r_sets, p_sets, abs_sets))

    class_map: dict[str, set[str]] = {}
    for rid, rxn in idx.reactions.items():
        r_uids = idx.rxn_reactant_idxs.get(rid, [])
        p_uids = idx.rxn_product_idxs.get(rid, [])
        if not r_uids or not p_uids:
            continue
        assigned: Optional[str] = None
        for name, r_sets, p_sets, abs_sets in rule_uid_sets:
            if not all(any(u in s for u in r_uids) for s in r_sets):
                continue
            if not all(any(u in s for u in p_uids) for s in p_sets):
                continue
            if abs_sets and any(any(u in s for u in p_uids) for s in abs_sets):
                continue
            assigned = name
            break
        if assigned:
            class_map.setdefault(assigned, set()).add(rid)
            if not rxn.get("reaction_type"):
                rxn["reaction_type"] = assigned

    idx.rxn_class_map = class_map
    return class_map


def _get_rxn_diff_fp(idx: ReactionIndex, rid: str) -> Optional[DataStructs.UIntSparseIntVect]:
    if rid in idx.rxn_diff_fps:
        return idx.rxn_diff_fps[rid]
    r_smiles = [idx.unique_smiles[u] for u in idx.rxn_reactant_idxs.get(rid, [])]
    p_smiles = [idx.unique_smiles[u] for u in idx.rxn_product_idxs.get(rid, [])]
    fp = compute_reaction_diff_fp(r_smiles, p_smiles)
    idx.rxn_diff_fps[rid] = fp
    return fp


def search_reactions(
    *,
    query_reactants: list[StandardizedMol],
    query_products: list[StandardizedMol],
    search_mode: SearchMode = "auto",
    ignore_stereo: bool = True,
    min_similarity: float = 0.35,
    filters: Optional[SearchFilters] = None,
    limit: int = 50,
    include_svg: bool = True,
    db_path: Path = DB_PATH,
) -> list[ReactionHit]:
    if not query_reactants and not query_products:
        return []

    idx = _load_index(db_path)
    if not idx.reactions:
        return []

    eligible_rids = {
        rid for rid, rxn in idx.reactions.items() if _passes_filters(rxn, filters)
    }
    if not eligible_rids:
        return []

    # Precompute BulkTanimoto against all unique molecules in C++ (fast even for 10k+ reactions)
    r_sim_arrays = [
        DataStructs.BulkTanimotoSimilarity(fp_from_bin(q.fp_bin), idx.unique_fps)
        for q in query_reactants
    ]
    p_sim_arrays = [
        DataStructs.BulkTanimotoSimilarity(fp_from_bin(q.fp_bin), idx.unique_fps)
        for q in query_products
    ]

    # (tier, score, r_sim, p_sim, rxn_diff_sim)
    matched: dict[str, tuple[str, float, Optional[float], Optional[float], Optional[float]]] = {}

    # Tier 1: Exact Match
    if search_mode in ("auto", "exact"):
        exact_ids = _find_exact_ids(idx, query_reactants, query_products, ignore_stereo)
        for rid in exact_ids:
            if rid in eligible_rids:
                matched[rid] = (
                    "exact",
                    1.0,
                    1.0 if query_reactants else None,
                    1.0 if query_products else None,
                    1.0 if (query_reactants and query_products) else None,
                )

    # Tier 2: Substructure Match (deduplicated over unique molecules)
    if search_mode in ("auto", "substructure"):
        r_uid_sets = [_matching_unique_uids_for_substructure(idx, q.mol) for q in query_reactants]
        p_uid_sets = [_matching_unique_uids_for_substructure(idx, q.mol) for q in query_products]

        possible = all(len(s) > 0 for s in r_uid_sets) and all(len(s) > 0 for s in p_uid_sets)
        if possible:
            for rid in eligible_rids:
                if rid in matched:
                    continue
                r_uids = idx.rxn_reactant_idxs.get(rid, [])
                p_uids = idx.rxn_product_idxs.get(rid, [])
                if r_uid_sets and not all(any(u in s for u in r_uids) for s in r_uid_sets):
                    continue
                if p_uid_sets and not all(any(u in s for u in p_uids) for s in p_uid_sets):
                    continue

                r_sim = _compute_side_similarity(r_sim_arrays, r_uids) if query_reactants else None
                p_sim = _compute_side_similarity(p_sim_arrays, p_uids) if query_products else None
                sims = [s for s in (r_sim, p_sim) if s is not None]
                avg_sim = sum(sims) / len(sims) if sims else 0.0
                score = 0.85 + 0.14 * avg_sim
                matched[rid] = ("substructure", score, r_sim, p_sim, None)

    # Tier 2.5: Reaction Core / Transformation Match (requires both SM & Product)
    if search_mode in ("auto", "reaction_core") and query_reactants and query_products:
        query_rxn_type = classify_transformation(
            [q.mol for q in query_reactants],
            [q.mol for q in query_products],
        )
        query_diff_fp = compute_reaction_diff_fp(
            [q.canonical_smiles for q in query_reactants],
            [q.canonical_smiles for q in query_products],
        )

        core_candidates: set[str] = set()
        if query_rxn_type:
            class_map = _ensure_rxn_class_map(idx)
            core_candidates |= (class_map.get(query_rxn_type, set()) & eligible_rids)

        # Rank core candidates by Morgan similarity + Reaction Difference Fingerprint
        # Cap diff-FP computation to top 200 by Morgan similarity so 10k+ DBs stay fast
        scored_core: list[tuple[float, str, float, float]] = []
        for rid in core_candidates:
            if rid in matched:
                continue
            r_uids = idx.rxn_reactant_idxs.get(rid, [])
            p_uids = idx.rxn_product_idxs.get(rid, [])
            if not r_uids or not p_uids:
                continue
            r_sim = _compute_side_similarity(r_sim_arrays, r_uids)
            p_sim = _compute_side_similarity(p_sim_arrays, p_uids)
            scored_core.append(((r_sim + p_sim) / 2.0, rid, r_sim, p_sim))

        scored_core.sort(key=lambda x: -x[0])
        for morgan_avg, rid, r_sim, p_sim in scored_core[:200]:
            diff_sim: Optional[float] = None
            if query_diff_fp is not None:
                target_diff_fp = _get_rxn_diff_fp(idx, rid)
                if target_diff_fp is not None:
                    diff_sim = float(DataStructs.TanimotoSimilarity(query_diff_fp, target_diff_fp))
            combined = 0.50 * (diff_sim if diff_sim is not None else morgan_avg) + 0.50 * morgan_avg
            score = 0.65 + 0.19 * combined
            matched[rid] = ("reaction_core", score, r_sim, p_sim, diff_sim)

    # Tier 3: Similarity Search
    if search_mode in ("auto", "similarity"):
        for rid in eligible_rids:
            if rid in matched:
                continue
            r_uids = idx.rxn_reactant_idxs.get(rid, [])
            p_uids = idx.rxn_product_idxs.get(rid, [])
            if query_reactants and not r_uids:
                continue
            if query_products and not p_uids:
                continue

            r_sim = _compute_side_similarity(r_sim_arrays, r_uids) if query_reactants else None
            p_sim = _compute_side_similarity(p_sim_arrays, p_uids) if query_products else None
            sims = [s for s in (r_sim, p_sim) if s is not None]
            combined = sum(sims) / len(sims) if sims else 0.0
            if combined >= min_similarity:
                matched[rid] = ("similarity", combined, r_sim, p_sim, None)

    ranked_ids = sorted(
        matched.keys(),
        key=lambda rid: (
            TIER_PRIORITY[matched[rid][0]],
            -matched[rid][1],
            -(idx.reactions[rid]["yield_pct"] if idx.reactions[rid]["yield_pct"] is not None else -1.0),
        ),
    )[:limit]

    hits: list[ReactionHit] = []
    for rid in ranked_ids:
        tier, score, r_sim, p_sim, diff_sim = matched[rid]
        r_smiles = [idx.unique_smiles[u] for u in idx.rxn_reactant_idxs.get(rid, [])]
        p_smiles = [idx.unique_smiles[u] for u in idx.rxn_product_idxs.get(rid, [])]
        hits.append(
            _dict_to_hit(
                idx.reactions[rid],
                r_smiles,
                p_smiles,
                match_tier=tier,
                score=score,
                reactant_similarity=r_sim,
                product_similarity=p_sim,
                reaction_diff_similarity=diff_sim,
                include_svg=include_svg,
            )
        )
    return hits


_COMMON_SMILES_NAMES: dict[str, str] = {}

_RAW_COMMON_CHEMICALS: dict[str, str] = {
    # Common Solvents
    "Cc1ccccc1": "Toluene",
    "C1COCCO1": "1,4-Dioxane",
    "C1CCOC1": "THF",
    "CN(C)C=O": "DMF",
    "CN(C)C(C)=O": "DMAc",
    "CN1CCCC1=O": "NMP",
    "CS(C)=O": "DMSO",
    "CC#N": "MeCN",
    "ClCCl": "DCM",
    "ClCCCl": "DCE",
    "CO": "MeOH",
    "CCO": "EtOH",
    "CC(C)O": "iPrOH",
    "CC(C)(C)O": "tBuOH",
    "O": "H2O",
    "CCOC(C)=O": "EtOAc",
    "CC(C)=O": "Acetone",
    "CCOCC": "Et2O",
    "COCCOC": "DME",
    "Clc1ccccc1": "Chlorobenzene",
    "c1ccccc1": "Benzene",
    # Common Catalysts & Ligands
    "CC(=O)O.CC(=O)O.[Pd]": "Pd(OAc)2",
    "CC(=O)[O-].CC(=O)[O-].[Pd+2]": "Pd(OAc)2",
    "c1ccc(P(c2ccccc2)c2ccccc2)cc1": "PPh3",
    "CCCCP(C12CC3CC(C1)CC(C2)C3)C12CC3CC(C1)CC(C2)C3": "cataCXium A",
    "O=C(/C=C/c1ccccc1)/C=C/c1ccccc1.O=C(/C=C/c1ccccc1)/C=C/c1ccccc1.O=C(/C=C/c1ccccc1)/C=C/c1ccccc1.[Pd].[Pd]": "Pd2(dba)3",
    "c1ccc(P(c2ccccc2)c2ccc3ccccc3c2-c2c(P(c3ccccc3)c3ccccc3)ccc3ccccc23)cc1": "BINAP",
    "CC1(C)c2cccc(P(c3ccccc3)c3ccccc3)c2Oc2c(P(c3ccccc3)c3ccccc3)cccc21": "XantPhos",
    "CN(C)c1ccccc1-c1ccccc1P(C1CCCCC1)C1CCCCC1": "DavePhos",
    "COc1cccc(OC)c1-c1ccccc1P(C1CCCCC1)C1CCCCC1": "SPhos",
    "CC(C)c1cc(C(C)C)c(-c2ccccc2P(C2CCCCC2)C2CCCCC2)c(C(C)C)c1": "XPhos",
    "CC(C)Oc1cccc(OC(C)C)c1-c1ccccc1P(C1CCCCC1)C1CCCCC1": "RuPhos",
    # Common Bases / Reagents
    "CCN(CC)CC": "Et3N",
    "CCN(C(C)C)C(C)C": "DIPEA",
    "CC(=O)O": "AcOH",
    "O=C(O)C(F)(F)F": "TFA",
}

for _raw_smi, _friendly in _RAW_COMMON_CHEMICALS.items():
    _m = Chem.MolFromSmiles(_raw_smi)
    if _m is not None:
        _COMMON_SMILES_NAMES[Chem.MolToSmiles(_m, canonical=True, isomericSmiles=False)] = _friendly


def _normalize_component_label(comp: ChemicalComponent) -> str:
    raw_name = (comp.name or "").strip()
    raw_smi = (comp.smiles or "").strip()

    # Prefer friendly name from SMILES map when name is missing or looks like raw SMILES
    candidate_smi = raw_smi or raw_name
    if candidate_smi:
        mol = Chem.MolFromSmiles(candidate_smi)
        if mol is not None:
            can_no_stereo = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=False)
            if can_no_stereo in _COMMON_SMILES_NAMES:
                return _COMMON_SMILES_NAMES[can_no_stereo]

    return raw_name or raw_smi


def _clean_component_names(components: list[ChemicalComponent]) -> list[str]:
    names: list[str] = []
    seen: set[str] = set()
    for c in components:
        label = _normalize_component_label(c)
        if not label:
            continue
        norm = label.lower()
        if norm not in seen:
            seen.add(norm)
            names.append(label)
    return sorted(names, key=lambda s: s.lower())


def group_hits_by_condition(
    hits: list[ReactionHit],
    group_by: GroupByMode = "catalyst_solvent",
) -> list[ConditionGroup]:
    if not hits or group_by == "none":
        return []

    buckets: dict[str, list[ReactionHit]] = {}
    bucket_meta: dict[str, tuple[list[str], list[str]]] = {}

    for hit in hits:
        cats = _clean_component_names(hit.conditions.catalysts)
        sols = _clean_component_names(hit.conditions.solvents)

        if group_by == "catalyst":
            key = "|".join(c.lower() for c in cats) or "__no_catalyst__"
            meta_cats, meta_sols = cats, []
        elif group_by == "solvent":
            key = "|".join(s.lower() for s in sols) or "__no_solvent__"
            meta_cats, meta_sols = [], sols
        else:
            cat_key = "+".join(c.lower() for c in cats) or "__no_catalyst__"
            sol_key = "+".join(s.lower() for s in sols) or "__no_solvent__"
            key = f"{cat_key}@@{sol_key}"
            meta_cats, meta_sols = cats, sols

        buckets.setdefault(key, []).append(hit)
        if key not in bucket_meta:
            bucket_meta[key] = (meta_cats, meta_sols)

    groups: list[ConditionGroup] = []
    for key, group_hits in buckets.items():
        cats, sols = bucket_meta[key]

        # Collect top common reagents across the group
        reagent_counter: Counter[str] = Counter()
        for h in group_hits:
            for r_name in _clean_component_names(h.conditions.reagents):
                reagent_counter[r_name] += 1
        top_reagents = [name for name, _ in reagent_counter.most_common(5)]

        # Aggregate solvents/catalysts if grouped by only one axis
        if group_by == "catalyst":
            sol_counter: Counter[str] = Counter()
            for h in group_hits:
                for s_name in _clean_component_names(h.conditions.solvents):
                    sol_counter[s_name] += 1
            sols = [name for name, _ in sol_counter.most_common(3)]
        elif group_by == "solvent":
            cat_counter: Counter[str] = Counter()
            for h in group_hits:
                for c_name in _clean_component_names(h.conditions.catalysts):
                    cat_counter[c_name] += 1
            cats = [name for name, _ in cat_counter.most_common(3)]

        yields = [h.yield_pct for h in group_hits if h.yield_pct is not None]
        temps = [h.conditions.temperature_c for h in group_hits if h.conditions.temperature_c is not None]
        times = [h.conditions.time_h for h in group_hits if h.conditions.time_h is not None]

        # Representative hit: best tier -> highest score -> highest yield
        rep = min(
            group_hits,
            key=lambda h: (
                TIER_PRIORITY[h.match_tier],
                -h.score,
                -(h.yield_pct if h.yield_pct is not None else -1.0),
            ),
        )

        cat_label = ", ".join(cats) if cats else "No catalyst / Unspecified"
        sol_label = ", ".join(sols) if sols else "Unspecified solvent"
        if group_by == "catalyst":
            label = cat_label
        elif group_by == "solvent":
            label = sol_label
        else:
            label = f"{cat_label}  |  {sol_label}"

        groups.append(
            ConditionGroup(
                group_key=key,
                label=label,
                catalysts=cats,
                solvents=sols,
                reagents=top_reagents,
                count=len(group_hits),
                best_match_tier=rep.match_tier,
                best_score=rep.score,
                avg_yield_pct=round(sum(yields) / len(yields), 1) if yields else None,
                max_yield_pct=round(max(yields), 1) if yields else None,
                min_yield_pct=round(min(yields), 1) if yields else None,
                avg_temp_c=round(sum(temps) / len(temps), 1) if temps else None,
                avg_time_h=round(sum(times) / len(times), 2) if times else None,
                reaction_ids=[h.id for h in group_hits],
                representative_hit=rep,
            )
        )

    groups.sort(
        key=lambda g: (
            TIER_PRIORITY[g.best_match_tier],
            -(g.max_yield_pct if g.max_yield_pct is not None else -1.0),
            -g.best_score,
            -g.count,
        )
    )
    return groups


def get_reaction_by_id(
    reaction_id: str,
    include_svg: bool = True,
    db_path: Path = DB_PATH,
) -> Optional[ReactionHit]:
    with get_connection(db_path) as conn:
        row = conn.execute("SELECT * FROM reactions WHERE id = ?", (reaction_id,)).fetchone()
        if row is None:
            return None
        parts = conn.execute(
            "SELECT role, canonical_smiles FROM participants WHERE reaction_id = ?",
            (reaction_id,),
        ).fetchall()
        r_smiles = [p["canonical_smiles"] for p in parts if p["role"] == "REACTANT"]
        p_smiles = [p["canonical_smiles"] for p in parts if p["role"] == "PRODUCT"]
        rxn = {
            "id": row["id"],
            "dataset_name": row["dataset_name"],
            "reaction_smiles": row["reaction_smiles"],
            "reaction_type": row["reaction_type"],
            "catalysts": json.loads(row["catalysts_json"] or "[]"),
            "reagents": json.loads(row["reagents_json"] or "[]"),
            "solvents": json.loads(row["solvents_json"] or "[]"),
            "temperature_c": row["temperature_c"],
            "time_h": row["time_h"],
            "atmosphere": row["atmosphere"],
            "yield_pct": row["yield_pct"],
            "source_type": row["source_type"],
            "source_id": row["source_id"],
            "procedure_text": row["procedure_text"],
        }
        return _dict_to_hit(
            rxn,
            r_smiles,
            p_smiles,
            match_tier="exact",
            score=1.0,
            reactant_similarity=None,
            product_similarity=None,
            include_svg=include_svg,
        )
