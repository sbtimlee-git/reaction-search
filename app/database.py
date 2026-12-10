from __future__ import annotations

import json
from pathlib import Path
import sqlite3
from typing import Any, Optional

from app.config import DB_PATH


SCHEMA_SQL = """
PRAGMA foreign_keys = ON;

CREATE TABLE IF NOT EXISTS reactions (
    id TEXT PRIMARY KEY,
    dataset_name TEXT NOT NULL,
    reaction_smiles TEXT NOT NULL,
    reaction_type TEXT,
    catalysts_json TEXT NOT NULL DEFAULT '[]',
    reagents_json TEXT NOT NULL DEFAULT '[]',
    solvents_json TEXT NOT NULL DEFAULT '[]',
    temperature_c REAL,
    time_h REAL,
    atmosphere TEXT,
    yield_pct REAL,
    source_type TEXT,
    source_id TEXT,
    procedure_text TEXT
);

CREATE TABLE IF NOT EXISTS participants (
    id INTEGER PRIMARY KEY AUTOINCREMENT,
    reaction_id TEXT NOT NULL,
    role TEXT NOT NULL CHECK(role IN ('REACTANT', 'PRODUCT')),
    canonical_smiles TEXT NOT NULL,
    inchikey TEXT NOT NULL,
    inchikey_14 TEXT NOT NULL,
    fp_bin BLOB NOT NULL,
    FOREIGN KEY (reaction_id) REFERENCES reactions(id) ON DELETE CASCADE
);

CREATE INDEX IF NOT EXISTS idx_participants_role_ik
    ON participants(role, inchikey);
CREATE INDEX IF NOT EXISTS idx_participants_role_ik14
    ON participants(role, inchikey_14);
CREATE INDEX IF NOT EXISTS idx_participants_rxn
    ON participants(reaction_id);
CREATE INDEX IF NOT EXISTS idx_reactions_dataset
    ON reactions(dataset_name);
"""


def get_connection(db_path: Path = DB_PATH) -> sqlite3.Connection:
    db_path.parent.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(str(db_path))
    conn.row_factory = sqlite3.Row
    conn.execute("PRAGMA foreign_keys = ON;")
    return conn


def init_db(db_path: Path = DB_PATH) -> None:
    with get_connection(db_path) as conn:
        conn.executescript(SCHEMA_SQL)
        conn.commit()


def upsert_reaction(
    conn: sqlite3.Connection,
    *,
    reaction_id: str,
    dataset_name: str,
    reaction_smiles: str,
    reaction_type: Optional[str],
    catalysts: list[dict[str, Optional[str]]],
    reagents: list[dict[str, Optional[str]]],
    solvents: list[dict[str, Optional[str]]],
    temperature_c: Optional[float],
    time_h: Optional[float],
    atmosphere: Optional[str],
    yield_pct: Optional[float],
    source_type: Optional[str],
    source_id: Optional[str],
    procedure_text: Optional[str],
    participants: list[dict[str, Any]],
) -> None:
    conn.execute(
        """
        INSERT INTO reactions (
            id, dataset_name, reaction_smiles, reaction_type,
            catalysts_json, reagents_json, solvents_json,
            temperature_c, time_h, atmosphere, yield_pct,
            source_type, source_id, procedure_text
        ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
        ON CONFLICT(id) DO UPDATE SET
            dataset_name = excluded.dataset_name,
            reaction_smiles = excluded.reaction_smiles,
            reaction_type = excluded.reaction_type,
            catalysts_json = excluded.catalysts_json,
            reagents_json = excluded.reagents_json,
            solvents_json = excluded.solvents_json,
            temperature_c = excluded.temperature_c,
            time_h = excluded.time_h,
            atmosphere = excluded.atmosphere,
            yield_pct = excluded.yield_pct,
            source_type = excluded.source_type,
            source_id = excluded.source_id,
            procedure_text = excluded.procedure_text
        """,
        (
            reaction_id,
            dataset_name,
            reaction_smiles,
            reaction_type,
            json.dumps(catalysts, ensure_ascii=False),
            json.dumps(reagents, ensure_ascii=False),
            json.dumps(solvents, ensure_ascii=False),
            temperature_c,
            time_h,
            atmosphere,
            yield_pct,
            source_type,
            source_id,
            procedure_text,
        ),
    )
    conn.execute("DELETE FROM participants WHERE reaction_id = ?", (reaction_id,))
    conn.executemany(
        """
        INSERT INTO participants (
            reaction_id, role, canonical_smiles, inchikey, inchikey_14, fp_bin
        ) VALUES (?, ?, ?, ?, ?, ?)
        """,
        [
            (
                reaction_id,
                p["role"],
                p["canonical_smiles"],
                p["inchikey"],
                p["inchikey_14"],
                p["fp_bin"],
            )
            for p in participants
        ],
    )


def get_db_stats(db_path: Path = DB_PATH) -> dict[str, Any]:
    with get_connection(db_path) as conn:
        total_reactions = conn.execute("SELECT COUNT(*) FROM reactions").fetchone()[0]
        total_participants = conn.execute("SELECT COUNT(*) FROM participants").fetchone()[0]
        rows = conn.execute(
            "SELECT dataset_name, COUNT(*) AS cnt FROM reactions GROUP BY dataset_name ORDER BY cnt DESC"
        ).fetchall()
        datasets = {row["dataset_name"]: row["cnt"] for row in rows}
    return {
        "total_reactions": total_reactions,
        "total_participants": total_participants,
        "datasets": datasets,
    }
