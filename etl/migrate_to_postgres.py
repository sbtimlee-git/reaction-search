"""
Migrate SQLite reaction database (`data/reactions.db`) to PostgreSQL (`DATABASE_URL`).

Requires `psycopg[binary]` (`pip install "psycopg[binary]>=3.2"`).

Usage:
    DATABASE_URL=postgresql://postgres:postgres@localhost:5432/reactions \
      python3 -m etl.migrate_to_postgres --sqlite data/reactions.db --batch-size 500
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path
import sqlite3

from app.config import DB_PATH

SCHEMA_PATH = Path(__file__).resolve().parent / "postgres_schema.sql"


def migrate_sqlite_to_postgres(
    sqlite_path: Path,
    pg_dsn: str,
    batch_size: int = 500,
) -> tuple[int, int]:
    try:
        import psycopg  # type: ignore[import-not-found]
    except ImportError as exc:
        raise RuntimeError(
            "psycopg is required for PostgreSQL migration. Install with: pip install 'psycopg[binary]>=3.2'"
        ) from exc

    schema_sql = SCHEMA_PATH.read_text(encoding="utf-8")
    src = sqlite3.connect(str(sqlite_path))
    src.row_factory = sqlite3.Row

    rxn_count = 0
    part_count = 0

    with psycopg.connect(pg_dsn) as pg_conn:
        with pg_conn.cursor() as cur:
            cur.execute(schema_sql)

            # 1. Stream reactions in batches
            rxn_cur = src.execute("SELECT * FROM reactions")
            while True:
                rows = rxn_cur.fetchmany(batch_size)
                if not rows:
                    break
                cur.executemany(
                    """
                    INSERT INTO reactions (
                        id, dataset_name, reaction_smiles, reaction_type,
                        catalysts_json, reagents_json, solvents_json,
                        temperature_c, time_h, atmosphere, yield_pct,
                        source_type, source_id, procedure_text
                    ) VALUES (
                        %s, %s, %s, %s, %s::jsonb, %s::jsonb, %s::jsonb,
                        %s, %s, %s, %s, %s, %s, %s
                    )
                    ON CONFLICT (id) DO UPDATE SET
                        dataset_name = EXCLUDED.dataset_name,
                        reaction_smiles = EXCLUDED.reaction_smiles,
                        reaction_type = EXCLUDED.reaction_type,
                        catalysts_json = EXCLUDED.catalysts_json,
                        reagents_json = EXCLUDED.reagents_json,
                        solvents_json = EXCLUDED.solvents_json,
                        temperature_c = EXCLUDED.temperature_c,
                        time_h = EXCLUDED.time_h,
                        atmosphere = EXCLUDED.atmosphere,
                        yield_pct = EXCLUDED.yield_pct,
                        source_type = EXCLUDED.source_type,
                        source_id = EXCLUDED.source_id,
                        procedure_text = EXCLUDED.procedure_text
                    """,
                    [
                        (
                            r["id"], r["dataset_name"], r["reaction_smiles"], r["reaction_type"],
                            r["catalysts_json"], r["reagents_json"], r["solvents_json"],
                            r["temperature_c"], r["time_h"], r["atmosphere"], r["yield_pct"],
                            r["source_type"], r["source_id"], r["procedure_text"],
                        )
                        for r in rows
                    ],
                )
                # Clear existing participants for updated reaction IDs to keep idempotent
                cur.execute(
                    "DELETE FROM participants WHERE reaction_id = ANY(%s)",
                    ([r["id"] for r in rows],),
                )
                rxn_count += len(rows)

            # 2. Stream participants in batches
            part_cur = src.execute(
                "SELECT reaction_id, role, canonical_smiles, inchikey, inchikey_14, fp_bin FROM participants"
            )
            while True:
                rows = part_cur.fetchmany(batch_size * 2)
                if not rows:
                    break
                cur.executemany(
                    """
                    INSERT INTO participants (
                        reaction_id, role, canonical_smiles, inchikey, inchikey_14, fp_bin
                    ) VALUES (%s, %s, %s, %s, %s, %s)
                    """,
                    [
                        (
                            r["reaction_id"], r["role"], r["canonical_smiles"],
                            r["inchikey"], r["inchikey_14"], r["fp_bin"],
                        )
                        for r in rows
                    ],
                )
                part_count += len(rows)

        pg_conn.commit()
    src.close()
    return rxn_count, part_count


def main() -> None:
    parser = argparse.ArgumentParser(description="Migrate SQLite reaction DB to PostgreSQL.")
    parser.add_argument("--sqlite", type=Path, default=DB_PATH, help="Source SQLite database path.")
    parser.add_argument(
        "--dsn",
        default=os.getenv("DATABASE_URL"),
        help="Target PostgreSQL DSN (or set DATABASE_URL env var).",
    )
    parser.add_argument("--batch-size", type=int, default=500)
    args = parser.parse_args()

    if not args.dsn:
        raise SystemExit("Error: pass --dsn or set DATABASE_URL.")

    rxn_n, part_n = migrate_sqlite_to_postgres(args.sqlite, args.dsn, batch_size=args.batch_size)
    print(f"Migrated {rxn_n:,} reactions and {part_n:,} participants to PostgreSQL.")


if __name__ == "__main__":
    main()
