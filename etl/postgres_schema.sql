-- PostgreSQL production schema for large-scale ORD / USPTO reaction databases (100k - 2M+ reactions)
-- Optional: enable RDKit Cartridge (`CREATE EXTENSION IF NOT EXISTS rdkit;`) for SQL-native substructure/Tanimoto.

CREATE TABLE IF NOT EXISTS reactions (
    id TEXT PRIMARY KEY,
    dataset_name TEXT NOT NULL,
    reaction_smiles TEXT NOT NULL,
    reaction_type TEXT,
    catalysts_json JSONB NOT NULL DEFAULT '[]'::jsonb,
    reagents_json JSONB NOT NULL DEFAULT '[]'::jsonb,
    solvents_json JSONB NOT NULL DEFAULT '[]'::jsonb,
    temperature_c DOUBLE PRECISION,
    time_h DOUBLE PRECISION,
    atmosphere TEXT,
    yield_pct DOUBLE PRECISION,
    source_type TEXT,
    source_id TEXT,
    procedure_text TEXT
);

CREATE TABLE IF NOT EXISTS participants (
    id BIGSERIAL PRIMARY KEY,
    reaction_id TEXT NOT NULL REFERENCES reactions(id) ON DELETE CASCADE,
    role TEXT NOT NULL CHECK (role IN ('REACTANT', 'PRODUCT')),
    canonical_smiles TEXT NOT NULL,
    inchikey TEXT NOT NULL,
    inchikey_14 TEXT NOT NULL,
    fp_bin BYTEA NOT NULL
);

CREATE INDEX IF NOT EXISTS idx_pg_participants_role_ik
    ON participants (role, inchikey);
CREATE INDEX IF NOT EXISTS idx_pg_participants_role_ik14
    ON participants (role, inchikey_14);
CREATE INDEX IF NOT EXISTS idx_pg_participants_rxn
    ON participants (reaction_id);
CREATE INDEX IF NOT EXISTS idx_pg_reactions_dataset
    ON reactions (dataset_name);
CREATE INDEX IF NOT EXISTS idx_pg_reactions_type
    ON reactions (reaction_type);
CREATE INDEX IF NOT EXISTS idx_pg_reactions_yield
    ON reactions (yield_pct DESC NULLS LAST);
CREATE INDEX IF NOT EXISTS idx_pg_reactions_catalysts_gin
    ON reactions USING GIN (catalysts_json);
CREATE INDEX IF NOT EXISTS idx_pg_reactions_solvents_gin
    ON reactions USING GIN (solvents_json);
