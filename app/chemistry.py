from __future__ import annotations

from dataclasses import dataclass
import json
from typing import Any, Optional, Union

from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import AllChem, Descriptors, rdFingerprintGenerator, rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.Chem.MolStandardize import rdMolStandardize

# Silence noisy RDKit stderr logs during batch parsing
RDLogger.DisableLog("rdApp.*")

_LARGEST_FRAGMENT = rdMolStandardize.LargestFragmentChooser()
_UNCHARGER = rdMolStandardize.Uncharger()
_MORGAN_GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)

_BOND_TYPE_MAP: dict[Any, Chem.BondType] = {
    1: Chem.BondType.SINGLE,
    "1": Chem.BondType.SINGLE,
    "SINGLE": Chem.BondType.SINGLE,
    "single": Chem.BondType.SINGLE,
    2: Chem.BondType.DOUBLE,
    "2": Chem.BondType.DOUBLE,
    "DOUBLE": Chem.BondType.DOUBLE,
    "double": Chem.BondType.DOUBLE,
    3: Chem.BondType.TRIPLE,
    "3": Chem.BondType.TRIPLE,
    "TRIPLE": Chem.BondType.TRIPLE,
    "triple": Chem.BondType.TRIPLE,
    1.5: Chem.BondType.AROMATIC,
    4: Chem.BondType.AROMATIC,
    "1.5": Chem.BondType.AROMATIC,
    "4": Chem.BondType.AROMATIC,
    "AROMATIC": Chem.BondType.AROMATIC,
    "aromatic": Chem.BondType.AROMATIC,
}


class StructureParseError(ValueError):
    """Raised when an input structure cannot be parsed into a valid RDKit molecule."""


@dataclass
class StandardizedMol:
    mol: Chem.Mol
    canonical_smiles: str
    canonical_smiles_no_stereo: str
    inchikey: str
    inchikey_14: str
    formula: str
    molecular_weight: float
    fp_bin: bytes
    detected_format: str


def _parse_custom_graph_json(payload: dict[str, Any]) -> Chem.Mol:
    """
    Convert a custom editor graph JSON (including ChemSketch ExportPayload / MoleculeGraph)
    into an RDKit Mol.
    Accepts:
      - ChemSketch ExportPayload: { molfile?, smiles?, sdf?, json? }
      - MoleculeGraph: { atoms: [...], bonds: [...] }
    """
    # ChemSketch ExportPayload: prefer molfile when non-empty (preserves 2D/stereo), fallback to smiles
    if isinstance(payload.get("molfile"), str) and "M  END" in payload["molfile"]:
        mol = Chem.MolFromMolBlock(payload["molfile"], sanitize=True, removeHs=True)
        if mol is not None and mol.GetNumAtoms() > 0:
            return mol

    if isinstance(payload.get("smiles"), str) and payload["smiles"].strip():
        mol = Chem.MolFromSmiles(payload["smiles"].strip())
        if mol is None:
            raise StructureParseError(f"Invalid SMILES in JSON payload: {payload['smiles']}")
        return mol

    if isinstance(payload.get("json"), str) and payload["json"].strip().startswith("{"):
        inner = json.loads(payload["json"])
        if isinstance(inner, dict) and "atoms" in inner:
            payload = inner

    atoms = payload.get("atoms")
    bonds = payload.get("bonds", [])
    if not isinstance(atoms, list) or len(atoms) == 0:
        raise StructureParseError("Custom JSON must contain a non-empty 'atoms' list.")

    rwmol = Chem.RWMol()
    id_to_idx: dict[Any, int] = {}
    has_coords = False
    coords: list[tuple[float, float, float]] = []

    for i, atom_data in enumerate(atoms):
        if not isinstance(atom_data, dict):
            raise StructureParseError(f"Atom entry at index {i} must be an object.")
        if "atomicNum" in atom_data:
            atom = Chem.Atom(int(atom_data["atomicNum"]))
        else:
            symbol = atom_data.get("element") or atom_data.get("symbol") or atom_data.get("label")
            if not symbol or not isinstance(symbol, str):
                raise StructureParseError(f"Atom at index {i} is missing 'element'/'symbol'/'atomicNum'.")
            atom = Chem.Atom(symbol.strip())

        if "charge" in atom_data and atom_data["charge"] is not None:
            atom.SetFormalCharge(int(atom_data["charge"]))
        if "isotope" in atom_data and atom_data["isotope"] is not None:
            atom.SetIsotope(int(atom_data["isotope"]))

        idx = rwmol.AddAtom(atom)
        atom_id = atom_data.get("id", i)
        id_to_idx[atom_id] = idx
        id_to_idx[i] = idx

        if "x" in atom_data and "y" in atom_data:
            has_coords = True
            coords.append((float(atom_data["x"]), float(atom_data["y"]), float(atom_data.get("z", 0.0))))
        else:
            coords.append((0.0, 0.0, 0.0))

    for j, bond_data in enumerate(bonds):
        if not isinstance(bond_data, dict):
            raise StructureParseError(f"Bond entry at index {j} must be an object.")
        a1 = bond_data.get("from", bond_data.get("source", bond_data.get("begin", bond_data.get("a1"))))
        a2 = bond_data.get("to", bond_data.get("target", bond_data.get("end", bond_data.get("a2"))))
        if a1 is None or a2 is None:
            raise StructureParseError(f"Bond at index {j} is missing endpoint keys (from/to or source/target).")
        if a1 not in id_to_idx or a2 not in id_to_idx:
            raise StructureParseError(f"Bond at index {j} references unknown atom id ({a1}, {a2}).")

        raw_order = bond_data.get("order", bond_data.get("type", 1))
        bond_type = _BOND_TYPE_MAP.get(raw_order)
        if bond_type is None:
            raise StructureParseError(f"Unsupported bond order/type: {raw_order}")
        rwmol.AddBond(id_to_idx[a1], id_to_idx[a2], bond_type)

    mol = rwmol.GetMol()
    if has_coords:
        conf = Chem.Conformer(mol.GetNumAtoms())
        for idx, (x, y, z) in enumerate(coords):
            conf.SetAtomPosition(idx, (x, y, z))
        mol.AddConformer(conf, assignId=True)

    try:
        Chem.SanitizeMol(mol)
    except Exception as exc:
        raise StructureParseError(f"Sanitization failed for custom JSON molecule: {exc}") from exc

    return mol


def _is_organic_fragment(mol: Chem.Mol) -> bool:
    """True if fragment has >= 3 heavy atoms or contains carbon (distinguishes reactants from simple inorganic salts)."""
    if mol.GetNumHeavyAtoms() >= 3:
        return True
    return any(atom.GetAtomicNum() == 6 for atom in mol.GetAtoms())


def _split_multi_organic_fragments(mol: Chem.Mol) -> list[Chem.Mol]:
    """
    If a single canvas contains multiple disconnected organic molecules (e.g. 2 reactants drawn together),
    split them into individual molecules. If it's one organic molecule + inorganic salt/counterion,
    keep it together so standardize_mol strips the counterion cleanly.
    """
    frags = list(Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True))
    if len(frags) <= 1:
        return [mol]
    organic_frags = [f for f in frags if _is_organic_fragment(f)]
    if len(organic_frags) >= 2:
        return organic_frags
    return [mol]


def detect_format(data: Union[str, dict[str, Any]], fmt: str = "auto") -> str:
    if fmt != "auto":
        return fmt
    if isinstance(data, dict):
        return "json"
    text = data.strip()
    if not text:
        raise StructureParseError("Empty structure input.")
    if text.startswith("{") and text.endswith("}"):
        return "json"
    if "$$$$" in text:
        return "sdf"
    if "M  END" in text or "V2000" in text or "V3000" in text:
        return "molfile"
    return "smiles"


def parse_input_molecules(data: Union[str, dict[str, Any]], fmt: str = "auto") -> tuple[list[Chem.Mol], str]:
    """
    Parse SMILES, Molfile V2000/V3000, SDF (single or multi-record), or Custom Graph JSON
    into a list of RDKit Mol objects plus the detected format name.
    """
    resolved_fmt = detect_format(data, fmt)

    if resolved_fmt == "json":
        payload = data if isinstance(data, dict) else json.loads(data)
        if isinstance(payload, dict) and "molecules" in payload and isinstance(payload["molecules"], list):
            mols = [_parse_custom_graph_json(item) for item in payload["molecules"]]
            return mols, "json"
        return [_parse_custom_graph_json(payload)], "json"

    if not isinstance(data, str):
        raise StructureParseError(f"Expected string payload for format '{resolved_fmt}'.")

    if resolved_fmt == "smiles":
        # Support dot-separated multi-component SMILES or newline-separated SMILES
        mols: list[Chem.Mol] = []
        for line in data.strip().splitlines():
            token = line.strip().split()[0] if line.strip() else ""
            if not token:
                continue
            mol = Chem.MolFromSmiles(token)
            if mol is None:
                raise StructureParseError(f"Invalid SMILES: '{token}'")
            mols.append(mol)
        if not mols:
            raise StructureParseError("No valid SMILES found.")
        return mols, "smiles"

    if resolved_fmt == "molfile":
        mol = Chem.MolFromMolBlock(data, sanitize=True, removeHs=True)
        if mol is None:
            raise StructureParseError("Invalid Molfile (V2000/V3000) block.")
        return [mol], "molfile"

    if resolved_fmt == "sdf":
        supplier = Chem.SDMolSupplier()
        supplier.SetData(data, sanitize=True, removeHs=True)
        mols = [m for m in supplier if m is not None]
        if not mols:
            raise StructureParseError("No valid molecules found in SDF input.")
        return mols, "sdf"

    raise StructureParseError(f"Unsupported format: {resolved_fmt}")


def compute_morgan_fp_bin(mol: Chem.Mol) -> bytes:
    fp = _MORGAN_GEN.GetFingerprint(mol)
    return DataStructs.BitVectToBinaryText(fp)


def fp_from_bin(fp_bin: bytes) -> DataStructs.ExplicitBitVect:
    return DataStructs.CreateFromBinaryText(fp_bin)


def tanimoto_from_bins(fp_bin_a: bytes, fp_bin_b: bytes) -> float:
    return float(DataStructs.TanimotoSimilarity(fp_from_bin(fp_bin_a), fp_from_bin(fp_bin_b)))


def standardize_mol(mol: Chem.Mol, detected_format: str = "smiles") -> StandardizedMol:
    """Cleanup, strip salts (largest fragment), uncharge, and compute canonical identifiers + Morgan FP."""
    cleaned = rdMolStandardize.Cleanup(mol)
    parent = _LARGEST_FRAGMENT.choose(cleaned)
    uncharged = _UNCHARGER.uncharge(parent)
    Chem.SanitizeMol(uncharged)

    # Clear atom map numbers if any (common in patent/ORD SMILES)
    for atom in uncharged.GetAtoms():
        atom.SetAtomMapNum(0)

    canonical_smiles = Chem.MolToSmiles(uncharged, canonical=True, isomericSmiles=True)
    canonical_smiles_no_stereo = Chem.MolToSmiles(uncharged, canonical=True, isomericSmiles=False)
    inchikey = Chem.MolToInchiKey(uncharged)
    inchikey_14 = inchikey[:14]
    formula = rdMolDescriptors.CalcMolFormula(uncharged)
    mw = round(float(Descriptors.MolWt(uncharged)), 2)
    fp_bin = compute_morgan_fp_bin(uncharged)

    return StandardizedMol(
        mol=uncharged,
        canonical_smiles=canonical_smiles,
        canonical_smiles_no_stereo=canonical_smiles_no_stereo,
        inchikey=inchikey,
        inchikey_14=inchikey_14,
        formula=formula,
        molecular_weight=mw,
        fp_bin=fp_bin,
        detected_format=detected_format,
    )


def standardize_input(data: Union[str, dict[str, Any]], fmt: str = "auto") -> list[StandardizedMol]:
    mols, detected = parse_input_molecules(data, fmt)
    results: list[StandardizedMol] = []
    for m in mols:
        for frag in _split_multi_organic_fragments(m):
            results.append(standardize_mol(frag, detected_format=detected))
    return results


def mol_to_svg(mol: Chem.Mol, width: int = 240, height: int = 150) -> str:
    mol_copy = Chem.Mol(mol)
    if mol_copy.GetNumConformers() == 0:
        AllChem.Compute2DCoords(mol_copy)
    drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
    drawer.drawOptions().clearBackground = False
    drawer.DrawMolecule(mol_copy)
    drawer.FinishDrawing()
    return drawer.GetDrawingText()


def reaction_to_svg(
    reactants: list[str],
    products: list[str],
    width: int = 560,
    height: int = 150,
) -> Optional[str]:
    rxn_smiles = f"{'.'.join(reactants)}>>{'.'.join(products)}"
    try:
        rxn = AllChem.ReactionFromSmarts(rxn_smiles, useSmiles=True)
        if rxn is None:
            return None
        drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
        drawer.drawOptions().clearBackground = False
        drawer.DrawReaction(rxn)
        drawer.FinishDrawing()
        return drawer.GetDrawingText()
    except Exception:
        return None


_CHEMSKETCH_SCALE = 1.5 / 46.0  # MOL_BOND_ANGSTROM / BOND_LENGTH in chemsketch/src/core/molfile.ts


def _extract_primary_arrow(annotations: list[dict[str, Any]]) -> Optional[dict[str, Any]]:
    arrows = [
        a for a in annotations
        if isinstance(a, dict)
        and a.get("type") == "arrow"
        and all(k in a for k in ("x1", "y1", "x2", "y2"))
    ]
    if not arrows:
        return None
    # Pick the longest arrow as the primary reaction arrow
    return max(
        arrows,
        key=lambda a: (float(a["x2"]) - float(a["x1"])) ** 2 + (float(a["y2"]) - float(a["y1"])) ** 2,
    )


def parse_chemsketch_reaction_canvas(
    payload: dict[str, Any],
) -> tuple[bool, Optional[str], Optional[str], list[StandardizedMol], list[StandardizedMol]]:
    """
    Parse a ChemSketch single-canvas reaction drawing containing a ReactionArrowAnnotation.
    Splits disconnected molecules into Starting Materials (tail side of arrow) and Products (head side)
    using vector dot-product projection against the arrow midpoint and direction.

    Returns: (has_arrow, label_above, label_below, reactants, products)
    """
    graph: dict[str, Any] = payload
    if isinstance(payload.get("json"), str) and payload["json"].strip().startswith("{"):
        parsed_inner = json.loads(payload["json"])
        if isinstance(parsed_inner, dict):
            graph = parsed_inner

    annotations = graph.get("annotations") or []
    arrow = _extract_primary_arrow(annotations)
    if arrow is None:
        # No arrow drawn: treat all molecules on canvas as reactants
        all_mols = standardize_input(payload, "json")
        return False, None, None, all_mols, []

    x1, y1 = float(arrow["x1"]), float(arrow["y1"])
    x2, y2 = float(arrow["x2"]), float(arrow["y2"])
    mx_px, my_px = (x1 + x2) / 2.0, (y1 + y2) / 2.0
    dx_px, dy_px = (x2 - x1), (y2 - y1)
    if dx_px == 0.0 and dy_px == 0.0:
        dx_px = 1.0  # degenerate arrow fallback: left -> right

    label_above = (arrow.get("labelAbove") or "").strip() or None
    label_below = (arrow.get("labelBelow") or "").strip() or None

    reactants: list[StandardizedMol] = []
    products: list[StandardizedMol] = []

    # Path A: Use molfile when present (preserves expanded superatoms & 2D wedge/dash stereo)
    molfile = payload.get("molfile")
    atoms_json = graph.get("atoms") or []
    if isinstance(molfile, str) and "M  END" in molfile and atoms_json:
        full_mol = Chem.MolFromMolBlock(molfile, sanitize=True, removeHs=True)
        if full_mol is not None and full_mol.GetNumAtoms() > 0 and full_mol.GetNumConformers() > 0:
            cx_px = sum(float(a.get("x", 0.0)) for a in atoms_json) / len(atoms_json)
            cy_px = sum(float(a.get("y", 0.0)) for a in atoms_json) / len(atoms_json)
            mx_mol = (mx_px - cx_px) * _CHEMSKETCH_SCALE
            my_mol = -(my_px - cy_px) * _CHEMSKETCH_SCALE
            dx_mol = dx_px * _CHEMSKETCH_SCALE
            dy_mol = -dy_px * _CHEMSKETCH_SCALE

            frags = list(Chem.GetMolFrags(full_mol, asMols=True, sanitizeFrags=True))
            for frag in frags:
                if not _is_organic_fragment(frag) and len(frags) > 2:
                    continue
                conf = frag.GetConformer()
                n = frag.GetNumAtoms()
                fx = sum(conf.GetAtomPosition(i).x for i in range(n)) / n
                fy = sum(conf.GetAtomPosition(i).y for i in range(n)) / n
                proj = (fx - mx_mol) * dx_mol + (fy - my_mol) * dy_mol
                std = standardize_mol(frag, detected_format="chemsketch_arrow")
                if proj < 0:
                    reactants.append(std)
                else:
                    products.append(std)
            return True, label_above, label_below, reactants, products

    # Path B: Split MoleculeGraph JSON connected components directly using canvas (x, y)
    bonds_json = graph.get("bonds") or []
    if not atoms_json:
        raise StructureParseError("Reaction canvas has an arrow but no atoms.")

    adj: dict[Any, list[Any]] = {a.get("id", i): [] for i, a in enumerate(atoms_json)}
    atom_by_id: dict[Any, dict[str, Any]] = {a.get("id", i): a for i, a in enumerate(atoms_json)}
    for b in bonds_json:
        u = b.get("from", b.get("source"))
        v = b.get("to", b.get("target"))
        if u in adj and v in adj:
            adj[u].append(v)
            adj[v].append(u)

    visited: set[Any] = set()
    for aid in atom_by_id:
        if aid in visited:
            continue
        comp_ids: set[Any] = set()
        stack = [aid]
        while stack:
            curr = stack.pop()
            if curr in visited:
                continue
            visited.add(curr)
            comp_ids.add(curr)
            stack.extend(adj[curr])

        comp_atoms = [atom_by_id[i] for i in comp_ids]
        comp_bonds = [
            b for b in bonds_json
            if b.get("from", b.get("source")) in comp_ids and b.get("to", b.get("target")) in comp_ids
        ]
        cx = sum(float(a.get("x", 0.0)) for a in comp_atoms) / len(comp_atoms)
        cy = sum(float(a.get("y", 0.0)) for a in comp_atoms) / len(comp_atoms)
        proj = (cx - mx_px) * dx_px + (cy - my_px) * dy_px

        sub_mol = _parse_custom_graph_json({"atoms": comp_atoms, "bonds": comp_bonds})
        std = standardize_mol(sub_mol, detected_format="chemsketch_arrow")
        if proj < 0:
            reactants.append(std)
        else:
            products.append(std)

    return True, label_above, label_below, reactants, products
