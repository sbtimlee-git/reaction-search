"""
Seed curated public literature organic reactions into the SQLite database.

Provides immediate coverage across common organic synthesis classes
(Suzuki-Miyaura, Buchwald-Hartwig, Amide coupling, Sonogashira, Heck,
Reductive amination, Oxidations, Reductions, Grignard, Esterification, etc.)
so the search engine and UI can be tested out-of-the-box alongside ORD datasets.

Usage:
    python -m etl.seed_sample
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from app.chemistry import standardize_input
from app.config import DB_PATH
from app.database import get_connection, init_db, upsert_reaction

SAMPLE_REACTIONS: list[dict[str, Any]] = [
    {
        "id": "seed-suzuki-001",
        "dataset_name": "Curated Literature Starter",
        "reaction_type": "Suzuki-Miyaura Cross-Coupling",
        "reactants": ["Brc1ccccc1", "OB(O)c1ccc(C)cc1"],
        "products": ["Cc1ccc(-c2ccccc2)cc1"],
        "catalysts": [{"name": "Pd(PPh3)4", "smiles": None}],
        "reagents": [{"name": "K2CO3", "smiles": "[K+].[K+].[O-]C(=O)[O-]"}],
        "solvents": [{"name": "1,4-Dioxane / H2O (4:1)", "smiles": "C1COCCO1"}],
        "temperature_c": 85.0,
        "time_h": 12.0,
        "atmosphere": "Nitrogen",
        "yield_pct": 92.0,
        "source_type": "doi",
        "source_id": "10.1021/cr00039a007",
        "procedure_text": "Bromobenzene (1.0 equiv), 4-methylphenylboronic acid (1.2 equiv), Pd(PPh3)4 (3 mol%), and K2CO3 (2.0 equiv) were stirred in dioxane/water (4:1) at 85 °C under N2 for 12 h.",
    },
    {
        "id": "seed-suzuki-002",
        "dataset_name": "Curated Literature Starter",
        "reaction_type": "Suzuki-Miyaura Cross-Coupling",
        "reactants": ["Brc1ccccc1", "OB(O)c1ccc(C)cc1"],
        "products": ["Cc1ccc(-c2ccccc2)cc1"],
        "catalysts": [{"name": "Pd(dppf)Cl2", "smiles": None}],
        "reagents": [{"name": "Cs2CO3", "smiles": None}],
        "solvents": [{"name": "THF / H2O (5:1)", "smiles": "C1CCOC1"}],
        "temperature_c": 65.0,
        "time_h": 6.0,
        "atmosphere": "Argon",
        "yield_pct": 88.5,
        "source_type": "doi",
        "source_id": "10.1021/jo048844c",
        "procedure_text": "Aryl bromide (1.0 equiv), boronic acid (1.1 equiv), Pd(dppf)Cl2 (2 mol%), and Cs2CO3 (2.5 equiv) in THF/H2O at 65 °C under Ar for 6 h.",
    },
    {
        "id": "seed-suzuki-003",
        "dataset_name": "Curated Literature Starter",
        "reaction_type": "Suzuki-Miyaura Cross-Coupling",
        "reactants": ["COc1ccc(Br)cc1", "OB(O)c1ccccc1"],
        "products": ["COc1ccc(-c2ccccc2)cc1"],
        "catalysts": [{"name": "Pd(OAc)2 / SPhos", "smiles": None}],
        "reagents": [{"name": "K3PO4", "smiles": None}],
        "solvents": [{"name": "Toluene", "smiles": "Cc1ccccc1"}],
        "temperature_c": 100.0,
        "time_h": 4.0,
        "atmosphere": "Nitrogen",
        "yield_pct": 95.0,
        "source_type": "doi",
        "source_id": "10.1021/ja050445u",
        "procedure_text": "4-Bromoanisole (1.0 equiv), phenylboronic acid (1.5 equiv), Pd(OAc)2 (1 mol%), SPhos (2 mol%), and K3PO4 (2.0 equiv) in toluene at 100 °C for 4 h.",
    },
    {
        "id": "seed-suzuki-004",
        "dataset_name": "Curated Literature Starter",
        "reaction_type": "Suzuki-Miyaura Cross-Coupling",
        "reactants": ["Clc1ccc(C#N)cc1", "OB(O)c1ccc(OC)cc1"],
        "products": ["COc1ccc(-c2ccc(C#N)cc2)cc1"],
        "catalysts": [{"name": "Pd2(dba)3 / XPhos", "smiles": None}],
        "reagents": [{"name": "K3PO4", "smiles": None}],
        "solvents": [{"name": "1,4-Dioxane", "smiles": "C1COCCO1"}],
        "temperature_c": 90.0,
        "time_h": 8.0,
        "atmosphere": "Argon",
        "yield_pct": 91.0,
        "source_type": "doi",
        "source_id": "10.1021/ja050445u",
        "procedure_text": "4-Chlorobenzonitrile (1.0 equiv), 4-methoxyphenylboronic acid (1.3 equiv), Pd2(dba)3 (1 mol%), XPhos (4 mol%), K3PO4 (2.0 equiv) in dioxane at 90 °C for 8 h.",
    },
    {
        "id": "seed-buchwald-001",
        "dataset_name": "Curated Literature Starter",
        "reaction_type": "Buchwald-Hartwig Amination",
        "reactants": ["Brc1ccccc1", "C1COCCN1"],
        "products": ["c1ccc(N2CCOCC2)cc1"],
        "catalysts": [{"name": "Pd2(dba)3 / RuPhos", "smiles": None}],
        "reagents": [{"name": "NaOtBu", "smiles": "CC(C)(C)[O-].[Na+]"}],
        "solvents": [{"name": "Toluene", "smiles": "Cc1ccccc1"}],
        "temperature_c": 100.0,
        "time_h": 16.0,
        "atmosphere": "Nitrogen",
        "yield_pct": 94.0,
        "source_type": "doi",
        "source_id": "10.1021/cr0683412",
        "procedure_text": "Bromobenzene (1.0 equiv), morpholine (1.2 equiv), Pd2(dba)3 (1 mol%), RuPhos (2 mol%), NaOtBu (1.4 equiv) in toluene at 100 °C for 16 h.",
    },
    {
        "id": "seed-buchwald-002",
        "dataset_name": "Curated Literature Starter",
        "reaction_type": "Buchwald-Hartwig Amination",
        "reactants": ["COc1ccc(Br)cc1", "Nc1ccccc1"],
        "products": ["COc1ccc(Nc2ccccc2)cc1"],
        "catalysts": [{"name": "Pd(OAc)2 / BINAP", "smiles": None}],
        "reagents": [{"name": "Cs2CO3", "smiles": None}],
        "solvents": [{"name": "Toluene", "smiles": "Cc1ccccc1"}],
        "temperature_c": 105.0,
        "time_h": 18.0,
        "atmosphere": "Argon",
        "yield_pct": 89.0,
        "source_type": "doi",
        "source_id": "10.1021/jo970492b",
        "procedure_text": "4-Bromoanisole (1.0 equiv), aniline (1.2 equiv), Pd(OAc)2 (2 mol%), rac-BINAP (3 mol%), Cs2CO3 (1.4 equiv) in toluene at 105 °C for 18 h.",
    },
    {
        "id": "seed-amide-001",
        "dataset_name": "Curated Literature Starter",
        "reaction_type": "Amide Coupling (HATU)",
        "reactants": ["O=C(O)c1ccccc1", "NCc1ccccc1"],
        "products": ["O=C(NCc1ccccc1)c1ccccc1"],
        "catalysts": [],
        "reagents": [
            {"name": "HATU", "smiles": None},
            {"name": "DIPEA", "smiles": "CCN(C(C)C)C(C)C"},
        ],
        "solvents": [{"name": "DMF", "smiles": "CN(C)C=O"}],
        "temperature_c": 25.0,
        "time_h": 3.0,
        "atmosphere": "Air",
        "yield_pct": 96.0,
        "source_type": "doi",
        "source_id": "10.1021/cr200018a",
        "procedure_text": "Benzoic acid (1.0 equiv), benzylamine (1.1 equiv), HATU (1.2 equiv), and DIPEA (2.5 equiv) in anhydrous DMF at rt for 3 h.",
    },
    {
        "id": "seed-amide-002",
        "dataset_name": "Curated Literature Starter",
        "reaction_type": "Amide Coupling (EDC/HOBt)",
        "reactants": ["O=C(O)c1ccccc1", "NCc1ccccc1"],
        "products": ["O=C(NCc1ccccc1)c1ccccc1"],
        "catalysts": [],
        "reagents": [
            {"name": "EDC·HCl", "smiles": None},
            {"name": "HOBt", "smiles": None},
            {"name": "Et3N", "smiles": "CCN(CC)CC"},
        ],
        "solvents": [{"name": "DCM", "smiles": "ClCCl"}],
        "temperature_c": 25.0,
        "time_h": 12.0,
        "atmosphere": "Nitrogen",
        "yield_pct": 87.0,
        "source_type": "doi",
        "source_id": "10.1021/cr200018a",
        "procedure_text": "Benzoic acid (1.0 equiv), benzylamine (1.05 equiv), EDC·HCl (1.2 equiv), HOBt (1.2 equiv), and Et3N (2.0 equiv) in DCM at rt overnight.",
    },
    {
        "id": "seed-sonogashira-001",
        "dataset_name": "Curated Literature Starter",
        "reaction_type": "Sonogashira Coupling",
        "reactants": ["Ic1ccccc1", "C#Cc1ccccc1"],
        "products": ["c1ccc(C#Cc2ccccc2)cc1"],
        "catalysts": [
            {"name": "PdCl2(PPh3)2", "smiles": None},
            {"name": "CuI", "smiles": None},
        ],
        "reagents": [{"name": "Et3N", "smiles": "CCN(CC)CC"}],
        "solvents": [{"name": "THF", "smiles": "C1CCOC1"}],
        "temperature_c": 25.0,
        "time_h": 4.0,
        "atmosphere": "Nitrogen",
        "yield_pct": 95.0,
        "source_type": "doi",
        "source_id": "10.1021/cr050992x",
        "procedure_text": "Iodobenzene (1.0 equiv), phenylacetylene (1.2 equiv), PdCl2(PPh3)2 (2 mol%), CuI (4 mol%), and Et3N (3.0 equiv) in degassed THF at rt for 4 h.",
    },
    {
        "id": "seed-heck-001",
        "dataset_name": "Curated Literature Starter",
        "reaction_type": "Mizoroki-Heck Reaction",
        "reactants": ["Brc1ccccc1", "C=CC(=O)OC"],
        "products": ["COC(=O)/C=C/c1ccccc1"],
        "catalysts": [{"name": "Pd(OAc)2 / P(o-tol)3", "smiles": None}],
        "reagents": [{"name": "Et3N", "smiles": "CCN(CC)CC"}],
        "solvents": [{"name": "DMF", "smiles": "CN(C)C=O"}],
        "temperature_c": 110.0,
        "time_h": 14.0,
        "atmosphere": "Nitrogen",
        "yield_pct": 89.0,
        "source_type": "doi",
        "source_id": "10.1021/cr9903048",
        "procedure_text": "Bromobenzene (1.0 equiv), methyl acrylate (1.5 equiv), Pd(OAc)2 (2 mol%), P(o-tol)3 (4 mol%), and Et3N (2.0 equiv) in DMF at 110 °C for 14 h.",
    },
    {
        "id": "seed-redamin-001",
        "dataset_name": "Curated Literature Starter",
        "reaction_type": "Reductive Amination",
        "reactants": ["O=Cc1ccccc1", "C1COCCN1"],
        "products": ["c1ccc(CN2CCOCC2)cc1"],
        "catalysts": [],
        "reagents": [
            {"name": "NaBH(OAc)3", "smiles": None},
            {"name": "AcOH", "smiles": "CC(=O)O"},
        ],
        "solvents": [{"name": "1,2-Dichloroethane", "smiles": "ClCCCl"}],
        "temperature_c": 25.0,
        "time_h": 6.0,
        "atmosphere": "Nitrogen",
        "yield_pct": 93.0,
        "source_type": "doi",
        "source_id": "10.1021/jo960057x",
        "procedure_text": "Benzaldehyde (1.0 equiv), morpholine (1.1 equiv), AcOH (1.0 equiv), and NaBH(OAc)3 (1.4 equiv) in DCE at rt for 6 h.",
    },
    {
        "id": "seed-oxid-001",
        "dataset_name": "Curated Literature Starter",
        "reaction_type": "Alcohol Oxidation (Dess-Martin)",
        "reactants": ["OCc1ccccc1"],
        "products": ["O=Cc1ccccc1"],
        "catalysts": [],
        "reagents": [{"name": "Dess-Martin Periodinane (DMP)", "smiles": None}],
        "solvents": [{"name": "DCM", "smiles": "ClCCl"}],
        "temperature_c": 25.0,
        "time_h": 1.5,
        "atmosphere": "Air",
        "yield_pct": 94.0,
        "source_type": "doi",
        "source_id": "10.1021/jo00170a070",
        "procedure_text": "Benzyl alcohol (1.0 equiv) and Dess-Martin periodinane (1.2 equiv) were stirred in DCM at 0 °C to rt for 1.5 h.",
    },
    {
        "id": "seed-oxid-002",
        "dataset_name": "Curated Literature Starter",
        "reaction_type": "Alcohol Oxidation (TEMPO/NaOCl)",
        "reactants": ["OCc1ccccc1"],
        "products": ["O=Cc1ccccc1"],
        "catalysts": [{"name": "TEMPO", "smiles": None}],
        "reagents": [
            {"name": "NaOCl", "smiles": None},
            {"name": "KBr", "smiles": None},
        ],
        "solvents": [{"name": "DCM / H2O", "smiles": "ClCCl"}],
        "temperature_c": 0.0,
        "time_h": 0.5,
        "atmosphere": "Air",
        "yield_pct": 91.0,
        "source_type": "doi",
        "source_id": "10.1021/jo00221a036",
        "procedure_text": "Benzyl alcohol (1.0 equiv), TEMPO (1 mol%), KBr (10 mol%), and aqueous NaOCl (pH 8.6) in DCM at 0 °C for 30 min.",
    },
    {
        "id": "seed-red-001",
        "dataset_name": "Curated Literature Starter",
        "reaction_type": "Ketone Reduction (NaBH4)",
        "reactants": ["CC(=O)c1ccccc1"],
        "products": ["CC(O)c1ccccc1"],
        "catalysts": [],
        "reagents": [{"name": "NaBH4", "smiles": None}],
        "solvents": [{"name": "MeOH", "smiles": "CO"}],
        "temperature_c": 0.0,
        "time_h": 1.0,
        "atmosphere": "Air",
        "yield_pct": 97.0,
        "source_type": "doi",
        "source_id": "10.1021/ja01151a039",
        "procedure_text": "Acetophenone (1.0 equiv) in MeOH was treated with NaBH4 (1.2 equiv) portionwise at 0 °C and stirred for 1 h.",
    },
    {
        "id": "seed-nitro-red-001",
        "dataset_name": "Curated Literature Starter",
        "reaction_type": "Nitro Reduction (Pd/C, H2)",
        "reactants": ["O=[N+]([O-])c1ccccc1"],
        "products": ["Nc1ccccc1"],
        "catalysts": [{"name": "10% Pd/C", "smiles": None}],
        "reagents": [{"name": "H2 (1 atm)", "smiles": "[H][H]"}],
        "solvents": [{"name": "EtOH", "smiles": "CCO"}],
        "temperature_c": 25.0,
        "time_h": 4.0,
        "atmosphere": "Hydrogen",
        "yield_pct": 98.0,
        "source_type": "doi",
        "source_id": "10.1021/op050085x",
        "procedure_text": "Nitrobenzene (1.0 equiv) and 10% Pd/C (5 wt%) in EtOH were stirred under H2 balloon at rt for 4 h.",
    },
    {
        "id": "seed-ester-001",
        "dataset_name": "Curated Literature Starter",
        "reaction_type": "Fischer Esterification",
        "reactants": ["O=C(O)c1ccccc1", "CCO"],
        "products": ["CCOC(=O)c1ccccc1"],
        "catalysts": [{"name": "H2SO4 (cat.)", "smiles": "O=S(=O)(O)O"}],
        "reagents": [],
        "solvents": [{"name": "EtOH", "smiles": "CCO"}],
        "temperature_c": 78.0,
        "time_h": 8.0,
        "atmosphere": "Air",
        "yield_pct": 89.0,
        "source_type": "doi",
        "source_id": "10.1002/cber.189502803176",
        "procedure_text": "Benzoic acid in ethanol with catalytic conc. H2SO4 (5 mol%) was refluxed at 78 °C for 8 h.",
    },
    {
        "id": "seed-boc-deprot-001",
        "dataset_name": "Curated Literature Starter",
        "reaction_type": "Boc Deprotection",
        "reactants": ["CC(C)(C)OC(=O)Nc1ccccc1"],
        "products": ["Nc1ccccc1"],
        "catalysts": [],
        "reagents": [{"name": "TFA", "smiles": "O=C(O)C(F)(F)F"}],
        "solvents": [{"name": "DCM", "smiles": "ClCCl"}],
        "temperature_c": 25.0,
        "time_h": 2.0,
        "atmosphere": "Air",
        "yield_pct": 96.0,
        "source_type": "doi",
        "source_id": "10.1002/9780470053485",
        "procedure_text": "N-Boc-aniline in DCM/TFA (4:1) was stirred at 0 °C to rt for 2 h, followed by basic aqueous workup.",
    },
    {
        "id": "seed-grignard-001",
        "dataset_name": "Curated Literature Starter",
        "reaction_type": "Grignard Addition",
        "reactants": ["O=Cc1ccccc1", "C[Mg]Br"],
        "products": ["CC(O)c1ccccc1"],
        "catalysts": [],
        "reagents": [],
        "solvents": [{"name": "THF", "smiles": "C1CCOC1"}],
        "temperature_c": 0.0,
        "time_h": 2.0,
        "atmosphere": "Nitrogen",
        "yield_pct": 91.0,
        "source_type": "doi",
        "source_id": "10.1021/jo01001a001",
        "procedure_text": "Benzaldehyde (1.0 equiv) in dry THF at 0 °C was treated dropwise with MeMgBr (1.2 equiv, 3.0 M in Et2O) under N2 for 2 h, then quenched with sat. NH4Cl.",
    },
]


def seed_sample_database(db_path: Path = DB_PATH) -> int:
    init_db(db_path)
    inserted = 0
    with get_connection(db_path) as conn:
        for item in SAMPLE_REACTIONS:
            participants: list[dict[str, Any]] = []
            r_smiles: list[str] = []
            p_smiles: list[str] = []

            for smi in item["reactants"]:
                for std in standardize_input(smi, "smiles"):
                    r_smiles.append(std.canonical_smiles)
                    participants.append(
                        {
                            "role": "REACTANT",
                            "canonical_smiles": std.canonical_smiles,
                            "inchikey": std.inchikey,
                            "inchikey_14": std.inchikey_14,
                            "fp_bin": std.fp_bin,
                        }
                    )

            for smi in item["products"]:
                for std in standardize_input(smi, "smiles"):
                    p_smiles.append(std.canonical_smiles)
                    participants.append(
                        {
                            "role": "PRODUCT",
                            "canonical_smiles": std.canonical_smiles,
                            "inchikey": std.inchikey,
                            "inchikey_14": std.inchikey_14,
                            "fp_bin": std.fp_bin,
                        }
                    )

            upsert_reaction(
                conn,
                reaction_id=item["id"],
                dataset_name=item["dataset_name"],
                reaction_smiles=f"{'.'.join(r_smiles)}>>{'.'.join(p_smiles)}",
                reaction_type=item.get("reaction_type"),
                catalysts=item.get("catalysts", []),
                reagents=item.get("reagents", []),
                solvents=item.get("solvents", []),
                temperature_c=item.get("temperature_c"),
                time_h=item.get("time_h"),
                atmosphere=item.get("atmosphere"),
                yield_pct=item.get("yield_pct"),
                source_type=item.get("source_type"),
                source_id=item.get("source_id"),
                procedure_text=item.get("procedure_text"),
                participants=participants,
            )
            inserted += 1
        conn.commit()
    return inserted


if __name__ == "__main__":
    count = seed_sample_database()
    print(f"Seeded {count} curated sample reactions into {DB_PATH}.")
