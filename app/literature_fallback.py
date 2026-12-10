from __future__ import annotations

import re
from typing import Optional
import requests

from app.models import LiteratureReference

_PUBCHEM_BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
_EUROPE_PMC_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"

_YIELD_RE = re.compile(r"\b(\d{1,3}(?:\.\d+)?)\s*%\s*(?:yield|isolated|conversion)?", re.IGNORECASE)
_TEMP_RE = re.compile(r"(-?\d{1,3})\s*(?:°C|℃|deg\s*C)", re.IGNORECASE)
_TIME_RE = re.compile(r"\b(\d{1,3}(?:\.\d+)?)\s*(?:h|hr|hrs|hours|min|minutes)\b", re.IGNORECASE)

_KNOWN_SOLVENTS = (
    "toluene", "dioxane", "THF", "DMF", "DMAc", "NMP", "DMSO", "MeCN", "acetonitrile",
    "DCM", "dichloromethane", "DCE", "MeOH", "methanol", "EtOH", "ethanol", "water",
    "EtOAc", "acetone", "DME", "chlorobenzene",
)
_KNOWN_CATALYSTS = (
    "Pd(OAc)2", "Pd2(dba)3", "Pd(PPh3)4", "Pd(dppf)Cl2", "PdCl2", "Pd/C",
    "BINAP", "XPhos", "SPhos", "RuPhos", "XantPhos", "BrettPhos", "DavePhos",
    "CuI", "CuBr", "HATU", "EDC", "HOBt", "TEMPO", "DMP", "NaBH4", "NaBH(OAc)3",
)


def resolve_smiles_to_name(smiles: str, timeout: float = 4.0) -> Optional[str]:
    """Resolve a canonical SMILES to a common/IUPAC name via PubChem PUG REST."""
    try:
        resp = requests.post(
            f"{_PUBCHEM_BASE}/compound/smiles/property/Title,IUPACName/JSON",
            data={"smiles": smiles},
            timeout=timeout,
        )
        if resp.status_code != 200:
            return None
        props = resp.json().get("PropertyTable", {}).get("Properties", [])
        if not props:
            return None
        return props[0].get("Title") or props[0].get("IUPACName")
    except Exception:
        return None


def extract_condition_hints(text: str) -> list[str]:
    """Extract lightweight condition hints (yields, temperatures, times, catalysts, solvents) from an abstract."""
    if not text:
        return []
    hints: list[str] = []

    yields = [m.group(1) for m in _YIELD_RE.finditer(text) if float(m.group(1)) <= 100.0]
    if yields:
        hints.append(f"Yield: up to {max(yields, key=float)}%")

    temps = [m.group(1) for m in _TEMP_RE.finditer(text)]
    if temps:
        hints.append(f"Temp: {', '.join(dict.fromkeys(temps[:2]))} °C")

    times = [m.group(0) for m in _TIME_RE.finditer(text)]
    if times:
        hints.append(f"Time: {', '.join(dict.fromkeys(times[:2]))}")

    lower = text.lower()
    found_cats = [c for c in _KNOWN_CATALYSTS if c.lower() in lower]
    if found_cats:
        hints.append(f"Catalyst/Reagent: {', '.join(found_cats[:4])}")

    found_sols = [s for s in _KNOWN_SOLVENTS if re.search(rf"\b{re.escape(s)}\b", text, re.IGNORECASE)]
    if found_sols:
        hints.append(f"Solvent: {', '.join(found_sols[:3])}")

    return hints


def search_europe_pmc_literature(
    *,
    reactant_smiles: list[str],
    product_smiles: list[str],
    detected_reaction_type: Optional[str] = None,
    limit: int = 8,
    timeout: float = 8.0,
) -> tuple[str, list[LiteratureReference]]:
    """
    Query Europe PMC REST API for peer-reviewed synthesis literature matching the
    detected reaction class and/or PubChem-resolved compound names.
    Returns (query_string, list[LiteratureReference]).
    """
    terms: list[str] = []

    if detected_reaction_type:
        # Clean parenthetical notes for better search recall
        clean_type = re.sub(r"\s*\(.*?\)", "", detected_reaction_type).strip()
        terms.append(f'"{clean_type}"')

    # Resolve up to 1 product and 1 reactant name via PubChem for targeted literature lookup
    resolved_names: list[str] = []
    for smi in (product_smiles[:1] + reactant_smiles[:1]):
        name = resolve_smiles_to_name(smi, timeout=3.5)
        if name and len(name) <= 45:
            resolved_names.append(name)

    if resolved_names:
        name_clause = " OR ".join(f'"{n}"' for n in resolved_names)
        terms.append(f"({name_clause})")

    if not terms:
        return "", []

    def _run_pmc(q: str) -> list[dict]:
        try:
            resp = requests.get(
                _EUROPE_PMC_URL,
                params={
                    "query": q,
                    "format": "json",
                    "resultType": "core",
                    "pageSize": limit,
                    "sort": "CITED desc",
                },
                timeout=timeout,
            )
            resp.raise_for_status()
            return resp.json().get("resultList", {}).get("result", [])
        except Exception:
            return []

    # Try strict combined query first, then gracefully relax if 0 hits
    candidate_queries: list[str] = [" AND ".join([*terms, '(synthesis OR coupling OR catalysis OR "yield")'])]
    if detected_reaction_type:
        short_type = re.sub(r"\s*(?:Cross-Coupling|Reaction|Coupling)\b", "", re.sub(r"\s*\(.*?\)", "", detected_reaction_type)).strip()
        if resolved_names:
            name_clause = " OR ".join(f'"{n}"' for n in resolved_names)
            candidate_queries.append(f'"{short_type}" AND ({name_clause})')
        candidate_queries.append(f'"{short_type}" AND (catalyst OR solvent) AND "yield"')

    query = candidate_queries[0]
    results: list[dict] = []
    for cq in candidate_queries:
        query = cq
        results = _run_pmc(cq)
        if results:
            break

    refs: list[LiteratureReference] = []
    for item in results:
        title = (item.get("title") or "").strip()
        if not title:
            continue
        doi = (item.get("doi") or "").strip() or None
        pmid = (item.get("pmid") or "").strip() or None
        url = (
            f"https://doi.org/{doi}"
            if doi
            else (f"https://europepmc.org/article/MED/{pmid}" if pmid else None)
        )
        abstract = re.sub(r"<[^>]+>", " ", item.get("abstractText") or "")
        abstract = re.sub(r"\s+", " ", abstract).strip()
        snippet = (abstract[:340] + "...") if len(abstract) > 340 else (abstract or None)
        hints = extract_condition_hints(abstract or title)

        refs.append(
            LiteratureReference(
                title=title,
                authors=item.get("authorString"),
                journal=(item.get("journalInfo") or {}).get("journal", {}).get("title") or item.get("journalTitle"),
                year=int(item["pubYear"]) if str(item.get("pubYear", "")).isdigit() else None,
                doi=doi,
                pmid=pmid,
                url=url,
                abstract_snippet=snippet,
                extracted_conditions=hints,
            )
        )

    return query, refs
