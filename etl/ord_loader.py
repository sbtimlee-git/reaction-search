"""
Open Reaction Database (ORD) ETL Loader.

Downloads or reads local ORD `.parquet` / `.pb.gz` dataset files using `ord-schema`,
standardizes reactants/products with RDKit (with SMILES standardization caching for fast HTE/USPTO ingest),
extracts reaction conditions (catalysts, reagents, solvents, temperature, time, atmosphere, yield, provenance),
and loads them into SQLite.

Usage:
    python3 -m etl.ord_loader --preset all
    python3 -m etl.ord_loader --preset uspto_grants_1986 --limit 3000
    python3 -m etl.ord_loader --url <parquet/pb.gz url> --limit 1000
    python3 -m etl.ord_loader --file path/to/ord_dataset.parquet --limit 1000
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Any, Optional
import pyarrow.parquet as pq
import requests

from ord_schema import message_helpers
from ord_schema.proto import dataset_pb2, reaction_pb2

from app.chemistry import StandardizedMol, standardize_input
from app.config import DATA_DIR, DB_PATH
from app.database import get_connection, init_db, upsert_reaction

# Verified public ORD datasets on GitHub (open-reaction-database/ord-data, Parquet format)
ORD_PRESETS: dict[str, dict[str, Any]] = {
    "uspto_grants_1986": {
        "name": "ORD USPTO Grants 1986 (General Organic)",
        "url": "https://github.com/open-reaction-database/ord-data/raw/main/data/00/ord_dataset-0078ecb24abd66512594995d2e098f5e.parquet",
        "default_limit": 5000,
    },
    "perera_suzuki": {
        "name": "ORD Suzuki-Miyaura HTE (Perera et al., Science 2018)",
        "url": "https://github.com/open-reaction-database/ord-data/raw/main/data/68/ord_dataset-68cb8b4b2b384e3d85b5b1efae58b203.parquet",
        "default_limit": 2000,
    },
    "ahneman_cn": {
        "name": "ORD Buchwald-Hartwig C-N HTE (Ahneman et al., Science 2018)",
        "url": "https://github.com/open-reaction-database/ord-data/raw/main/data/46/ord_dataset-46ff9a32d9e04016b9380b1b1ef949c3.parquet",
        "default_limit": 2000,
    },
    "az_eln_buchwald": {
        "name": "ORD AstraZeneca ELN (Buchwald-Hartwig)",
        "url": "https://github.com/open-reaction-database/ord-data/raw/main/data/00/ord_dataset-00005539a1e04c809a9a78647bea649c.parquet",
        "default_limit": 750,
    },
    "imidazopyridines": {
        "name": "ORD 3-Component Imidazopyridines",
        "url": "https://github.com/open-reaction-database/ord-data/raw/main/data/10/ord_dataset-10b940e7982c4622b1e1ac879394aba6.parquet",
        "default_limit": 384,
    },
    "reizman_suzuki": {
        "name": "ORD Reizman Suzuki Cross-Coupling Optimization",
        "url": "https://github.com/open-reaction-database/ord-data/raw/main/data/20/ord_dataset-2038a3c967db4a32a8fbce288437e929.parquet",
        "default_limit": 96,
    },
}


def _extract_compound_smiles_and_name(compound: reaction_pb2.Compound) -> tuple[Optional[str], Optional[str]]:
    smiles: Optional[str] = None
    name: Optional[str] = None
    for ident in compound.identifiers:
        if ident.type == reaction_pb2.CompoundIdentifier.SMILES and not smiles:
            smiles = ident.value.strip()
        elif ident.type == reaction_pb2.CompoundIdentifier.NAME and not name:
            name = ident.value.strip()
    return smiles, name


def _extract_temperature_c(rxn: reaction_pb2.Reaction) -> Optional[float]:
    temp = rxn.conditions.temperature.setpoint
    if not temp.value and temp.units == reaction_pb2.Temperature.UNSPECIFIED:
        return None
    val = float(temp.value)
    if temp.units == reaction_pb2.Temperature.CELSIUS:
        return round(val, 2)
    if temp.units == reaction_pb2.Temperature.KELVIN:
        return round(val - 273.15, 2)
    if temp.units == reaction_pb2.Temperature.FAHRENHEIT:
        return round((val - 32.0) * 5.0 / 9.0, 2)
    return None


def _extract_time_h(rxn: reaction_pb2.Reaction) -> Optional[float]:
    for outcome in rxn.outcomes:
        t = outcome.reaction_time
        if not t.value and t.units == reaction_pb2.Time.UNSPECIFIED:
            continue
        val = float(t.value)
        if t.units == reaction_pb2.Time.HOUR:
            return round(val, 3)
        if t.units == reaction_pb2.Time.MINUTE:
            return round(val / 60.0, 3)
        if t.units == reaction_pb2.Time.SECOND:
            return round(val / 3600.0, 4)
        if t.units == reaction_pb2.Time.DAY:
            return round(val * 24.0, 2)
    return None


def _extract_atmosphere(rxn: reaction_pb2.Reaction) -> Optional[str]:
    atm = rxn.conditions.pressure.atmosphere
    if atm.type == reaction_pb2.PressureConditions.Atmosphere.UNSPECIFIED:
        return None
    if atm.details:
        return atm.details
    return reaction_pb2.PressureConditions.Atmosphere.AtmosphereType.Name(atm.type).replace("_", " ").title()


def _extract_provenance(rxn: reaction_pb2.Reaction) -> tuple[Optional[str], Optional[str]]:
    prov = rxn.provenance
    if prov.doi:
        return "doi", prov.doi.strip()
    if prov.patent:
        return "patent", prov.patent.strip()
    if rxn.reaction_id:
        return "ord", rxn.reaction_id
    return None, None


def _cached_standardize(
    smi: str,
    cache: dict[str, Optional[list[StandardizedMol]]],
) -> list[StandardizedMol]:
    if smi in cache:
        return cache[smi] or []
    try:
        res = standardize_input(smi, "smiles")
    except Exception:
        res = None
    cache[smi] = res
    return res or []


def parse_ord_reaction(
    rxn: reaction_pb2.Reaction,
    dataset_name: str,
    std_cache: Optional[dict[str, Optional[list[StandardizedMol]]]] = None,
) -> Optional[dict[str, Any]]:
    cache = std_cache if std_cache is not None else {}

    reactants_smiles: list[str] = []
    products_smiles: list[str] = []
    catalysts: list[dict[str, Optional[str]]] = []
    reagents: list[dict[str, Optional[str]]] = []
    solvents: list[dict[str, Optional[str]]] = []
    participants: list[dict[str, Any]] = []

    seen_reactant_iks: set[str] = set()
    seen_product_iks: set[str] = set()

    for _, rxn_input in rxn.inputs.items():
        for comp in rxn_input.components:
            smi, name = _extract_compound_smiles_and_name(comp)
            role = comp.reaction_role

            if role == reaction_pb2.ReactionRole.SOLVENT:
                solvents.append({"name": name or smi, "smiles": smi})
                continue
            if role == reaction_pb2.ReactionRole.CATALYST:
                catalysts.append({"name": name or smi, "smiles": smi})
                continue
            if role == reaction_pb2.ReactionRole.REAGENT:
                reagents.append({"name": name or smi, "smiles": smi})
                continue

            if not smi:
                continue

            for std in _cached_standardize(smi, cache):
                if std.inchikey not in seen_reactant_iks:
                    seen_reactant_iks.add(std.inchikey)
                    reactants_smiles.append(std.canonical_smiles)
                    participants.append(
                        {
                            "role": "REACTANT",
                            "canonical_smiles": std.canonical_smiles,
                            "inchikey": std.inchikey,
                            "inchikey_14": std.inchikey_14,
                            "fp_bin": std.fp_bin,
                        }
                    )

    yield_pct: Optional[float] = None
    for outcome in rxn.outcomes:
        for prod in outcome.products:
            smi, _ = _extract_compound_smiles_and_name(prod)
            if smi:
                for std in _cached_standardize(smi, cache):
                    if std.inchikey not in seen_product_iks:
                        seen_product_iks.add(std.inchikey)
                        products_smiles.append(std.canonical_smiles)
                        participants.append(
                            {
                                "role": "PRODUCT",
                                "canonical_smiles": std.canonical_smiles,
                                "inchikey": std.inchikey,
                                "inchikey_14": std.inchikey_14,
                                "fp_bin": std.fp_bin,
                            }
                        )

            for meas in prod.measurements:
                if meas.type == reaction_pb2.ProductMeasurement.YIELD and meas.HasField("percentage"):
                    val = float(meas.percentage.value)
                    if 0.0 <= val <= 100.0:
                        if yield_pct is None or val > yield_pct:
                            yield_pct = round(val, 2)

    if not reactants_smiles or not products_smiles:
        return None

    source_type, source_id = _extract_provenance(rxn)
    procedure_text = rxn.notes.procedure_details.strip() if rxn.notes.procedure_details else None
    rxn_id = rxn.reaction_id or f"ord_{abs(hash((tuple(reactants_smiles), tuple(products_smiles))))}"

    return {
        "reaction_id": rxn_id,
        "dataset_name": dataset_name,
        "reaction_smiles": f"{'.'.join(reactants_smiles)}>>{'.'.join(products_smiles)}",
        "reaction_type": None,
        "catalysts": catalysts,
        "reagents": reagents,
        "solvents": solvents,
        "temperature_c": _extract_temperature_c(rxn),
        "time_h": _extract_time_h(rxn),
        "atmosphere": _extract_atmosphere(rxn),
        "yield_pct": yield_pct,
        "source_type": source_type,
        "source_id": source_id,
        "procedure_text": procedure_text,
        "participants": participants,
    }


def download_file(url: str, dest: Path) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    resp = requests.get(url, stream=True, timeout=120)
    resp.raise_for_status()
    with open(dest, "wb") as f:
        for chunk in resp.iter_content(chunk_size=131072):
            if chunk:
                f.write(chunk)
    return dest


def _iter_ord_reactions(file_path: Path) -> tuple[str, list[reaction_pb2.Reaction]]:
    if file_path.suffix == ".parquet":
        table = pq.read_table(str(file_path))
        meta = table.schema.metadata or {}
        meta_name = meta.get(b"ord.name", b"").decode("utf-8", errors="ignore").strip()
        reactions: list[reaction_pb2.Reaction] = []
        for raw_bytes in table.column("reaction").to_pylist():
            rxn = reaction_pb2.Reaction()
            rxn.ParseFromString(raw_bytes)
            reactions.append(rxn)
        return meta_name or file_path.stem, reactions

    dataset = message_helpers.load_message(str(file_path), dataset_pb2.Dataset)
    return dataset.name or file_path.stem, list(dataset.reactions)


def load_ord_file(
    file_path: Path,
    *,
    dataset_name: Optional[str] = None,
    limit: Optional[int] = None,
    db_path: Path = DB_PATH,
) -> int:
    init_db(db_path)
    default_name, reactions = _iter_ord_reactions(file_path)
    resolved_name = dataset_name or default_name

    std_cache: dict[str, Optional[list[StandardizedMol]]] = {}
    inserted = 0
    with get_connection(db_path) as conn:
        conn.execute("PRAGMA synchronous = NORMAL;")
        conn.execute("PRAGMA journal_mode = WAL;")
        for rxn in reactions:
            if limit is not None and inserted >= limit:
                break
            parsed = parse_ord_reaction(rxn, resolved_name, std_cache=std_cache)
            if parsed is None:
                continue
            upsert_reaction(conn, **parsed)
            inserted += 1
        conn.commit()
    return inserted


def load_preset(
    preset_key: str,
    *,
    limit: Optional[int] = None,
    custom_name: Optional[str] = None,
    db_path: Path = DB_PATH,
) -> int:
    preset = ORD_PRESETS[preset_key]
    ext = ".parquet" if preset["url"].endswith(".parquet") else ".pb.gz"
    dest = DATA_DIR / "ord_cache" / f"{preset_key}{ext}"
    if not dest.exists():
        print(f"Downloading {preset['name']} ...")
        download_file(preset["url"], dest)
    effective_limit = limit if limit is not None else preset.get("default_limit")
    count = load_ord_file(
        dest,
        dataset_name=custom_name or preset["name"],
        limit=effective_limit,
        db_path=db_path,
    )
    print(f"Loaded {count} reactions from '{preset_key}' into {db_path}.")
    return count


def discover_and_load_ord_datasets(
    max_datasets: int,
    *,
    limit_per_dataset: int = 2000,
    db_path: Path = DB_PATH,
) -> int:
    """
    Auto-discover public ORD `.parquet` files from `open-reaction-database/ord-data` shards
    and batch-load up to `max_datasets` datasets into SQLite.
    """
    loaded_datasets = 0
    total_reactions = 0
    for shard_int in range(256):
        if loaded_datasets >= max_datasets:
            break
        shard = f"{shard_int:02x}"
        api_url = f"https://api.github.com/repos/open-reaction-database/ord-data/contents/data/{shard}"
        try:
            resp = requests.get(api_url, timeout=20)
            if resp.status_code != 200:
                continue
            entries = resp.json()
        except Exception:
            continue

        for entry in entries:
            if loaded_datasets >= max_datasets:
                break
            name = entry.get("name", "")
            if not name.endswith(".parquet"):
                continue
            raw_url = f"https://github.com/open-reaction-database/ord-data/raw/main/data/{shard}/{name}"
            dest = DATA_DIR / "ord_cache" / name
            try:
                if not dest.exists():
                    print(f"[discover {loaded_datasets + 1}/{max_datasets}] Downloading {shard}/{name} ...")
                    download_file(raw_url, dest)
                cnt = load_ord_file(dest, limit=limit_per_dataset, db_path=db_path)
                print(f"  -> Loaded {cnt} reactions from {name}")
                total_reactions += cnt
                loaded_datasets += 1
            except Exception as exc:
                print(f"  -> Skipping {name}: {exc}")
                continue
    return total_reactions


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Load Open Reaction Database (.parquet or .pb.gz) datasets into SQLite."
    )
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument(
        "--preset",
        choices=["all", *ORD_PRESETS.keys()],
        help="Built-in public ORD dataset preset, or 'all' to load all curated public datasets.",
    )
    group.add_argument(
        "--discover",
        type=int,
        metavar="N",
        help="Auto-discover and batch-load N public ORD/USPTO parquet datasets from GitHub.",
    )
    group.add_argument("--url", help="Direct URL to an ORD .parquet or .pb.gz file.")
    group.add_argument("--file", type=Path, help="Path to a local ORD .parquet or .pb.gz file.")
    parser.add_argument("--name", help="Optional custom dataset name.")
    parser.add_argument(
        "--limit",
        type=int,
        default=None,
        help="Max reactions to load per dataset (default: preset default or 2000 for --discover).",
    )
    parser.add_argument("--db", type=Path, default=DB_PATH, help="SQLite DB path.")
    args = parser.parse_args()

    if args.discover is not None:
        total = discover_and_load_ord_datasets(
            args.discover,
            limit_per_dataset=args.limit or 2000,
            db_path=args.db,
        )
        print(f"Total loaded via discovery: {total} reactions.")
        return

    if args.preset == "all":
        total = 0
        for key in ORD_PRESETS:
            total += load_preset(key, limit=args.limit, db_path=args.db)
        print(f"Total loaded across all presets: {total} reactions.")
        return

    if args.preset:
        load_preset(args.preset, limit=args.limit, custom_name=args.name, db_path=args.db)
        return

    if args.url:
        filename = args.url.rstrip("/").split("/")[-1]
        dest = DATA_DIR / "ord_cache" / filename
        if not dest.exists():
            print(f"Downloading {args.url} ...")
            download_file(args.url, dest)
        file_path = dest
        ds_name = args.name or filename
    else:
        file_path = args.file
        ds_name = args.name

    effective_limit = args.limit if args.limit is not None else 1000
    count = load_ord_file(file_path, dataset_name=ds_name, limit=effective_limit, db_path=args.db)
    print(f"Loaded {count} reactions from '{file_path.name}' into {args.db}.")


if __name__ == "__main__":
    main()
