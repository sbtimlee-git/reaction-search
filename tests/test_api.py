from __future__ import annotations

from pathlib import Path
from fastapi.testclient import TestClient
import pytest
from rdkit import Chem

from app import config
from app.chemistry import standardize_input
from app.main import app
from etl.seed_sample import seed_sample_database


@pytest.fixture(scope="module")
def client(tmp_path_factory: pytest.TempPathFactory) -> TestClient:
    db_file: Path = tmp_path_factory.mktemp("db") / "test_reactions.db"
    config.DB_PATH = db_file
    # Also update module-level references imported by app.main / app.search_engine
    import app.main as main_mod
    import app.search_engine as search_mod

    main_mod.DB_PATH = db_file
    search_mod.DB_PATH = db_file
    seed_sample_database(db_file)
    return TestClient(app)


def test_multi_format_adapters() -> None:
    # 1. SMILES with salt (Na+ benzoate -> benzoic acid)
    std_smiles = standardize_input("O=C([O-])c1ccccc1.[Na+]", "smiles")[0]
    assert std_smiles.canonical_smiles == "O=C(O)c1ccccc1"

    # 2. Molfile V2000
    mol = Chem.MolFromSmiles("Brc1ccccc1")
    molblock = Chem.MolToMolBlock(mol)
    std_mol = standardize_input(molblock, "auto")[0]
    assert std_mol.detected_format == "molfile"
    assert std_mol.canonical_smiles == "Brc1ccccc1"

    # 3. Multi-record SDF
    mol2 = Chem.MolFromSmiles("OB(O)c1ccc(C)cc1")
    sdf = f"{Chem.MolToMolBlock(mol)}\n$$$$\n{Chem.MolToMolBlock(mol2)}\n$$$$\n"
    std_sdf = standardize_input(sdf, "auto")
    assert len(std_sdf) == 2
    assert std_sdf[0].detected_format == "sdf"

    # 4. Custom Editor Graph JSON (ethanol)
    custom_json = {
        "atoms": [
            {"id": "a1", "element": "C"},
            {"id": "a2", "element": "C"},
            {"id": "a3", "element": "O"},
        ],
        "bonds": [
            {"from": "a1", "to": "a2", "order": 1},
            {"from": "a2", "to": "a3", "order": "SINGLE"},
        ],
    }
    std_json = standardize_input(custom_json, "auto")[0]
    assert std_json.detected_format == "json"
    assert std_json.canonical_smiles == "CCO"


def test_normalize_endpoint(client: TestClient) -> None:
    resp = client.post(
        "/api/v1/normalize",
        json={"structure": {"data": "Brc1ccccc1", "format": "auto"}, "include_svg": True},
    )
    assert resp.status_code == 200
    body = resp.json()
    assert len(body["molecules"]) == 1
    assert body["molecules"][0]["canonical_smiles"] == "Brc1ccccc1"
    assert "<svg" in body["molecules"][0]["svg"]


def test_exact_search_suzuki(client: TestClient) -> None:
    resp = client.post(
        "/api/v1/search",
        json={
            "reactants": [
                {"data": "Brc1ccccc1", "format": "smiles"},
                {"data": "OB(O)c1ccc(C)cc1", "format": "smiles"},
            ],
            "products": [{"data": "Cc1ccc(-c2ccccc2)cc1", "format": "smiles"}],
            "search_mode": "auto",
        },
    )
    assert resp.status_code == 200
    data = resp.json()
    assert data["total_hits"] >= 2
    assert data["hits"][0]["match_tier"] == "exact"
    assert data["hits"][0]["yield_pct"] == 92.0  # sorted by yield DESC among exact matches


def test_similarity_search_fluorinated_analog(client: TestClient) -> None:
    # 4-fluorobromobenzene + 4-tolylboronic acid -> not in seed DB, should match Suzuki via reaction_core in auto mode
    resp = client.post(
        "/api/v1/search",
        json={
            "reactants": [
                {"data": "Fc1ccc(Br)cc1", "format": "auto"},
                {"data": "OB(O)c1ccc(C)cc1", "format": "auto"},
            ],
            "products": [{"data": "Cc1ccc(-c2ccc(F)cc2)cc1", "format": "auto"}],
            "search_mode": "auto",
            "min_similarity": 0.4,
        },
    )
    assert resp.status_code == 200
    data = resp.json()
    assert data["detected_reaction_type"] == "Suzuki-Miyaura Cross-Coupling"
    assert data["total_hits"] >= 1
    assert data["hits"][0]["match_tier"] == "reaction_core"
    assert data["hits"][0]["reaction_diff_similarity"] is not None
    assert "Suzuki" in (data["hits"][0]["reaction_type"] or "")

    # Explicit similarity mode returns similarity tier
    resp_sim = client.post(
        "/api/v1/search",
        json={
            "reactants": [
                {"data": "Fc1ccc(Br)cc1", "format": "auto"},
                {"data": "OB(O)c1ccc(C)cc1", "format": "auto"},
            ],
            "products": [{"data": "Cc1ccc(-c2ccc(F)cc2)cc1", "format": "auto"}],
            "search_mode": "similarity",
            "min_similarity": 0.4,
            "include_svg": False,
        },
    )
    assert resp_sim.status_code == 200
    assert resp_sim.json()["hits"][0]["match_tier"] == "similarity"


def test_search_with_filters_and_detail(client: TestClient) -> None:
    resp = client.post(
        "/api/v1/search",
        json={
            "reactants": [{"data": "O=C(O)c1ccccc1", "format": "smiles"}],
            "products": [{"data": "O=C(NCc1ccccc1)c1ccccc1", "format": "smiles"}],
            "filters": {"solvent": "DMF", "min_yield": 90},
        },
    )
    assert resp.status_code == 200
    data = resp.json()
    assert data["total_hits"] == 1
    hit_id = data["hits"][0]["id"]

    detail = client.get(f"/api/v1/reactions/{hit_id}")
    assert detail.status_code == 200
    assert detail.json()["id"] == hit_id


def test_condition_grouping_modes(client: TestClient) -> None:
    # Suzuki exact search returns 2 hits with different catalyst+solvent pairs
    resp = client.post(
        "/api/v1/search",
        json={
            "reactants": [
                {"data": "Brc1ccccc1", "format": "smiles"},
                {"data": "OB(O)c1ccc(C)cc1", "format": "smiles"},
            ],
            "products": [{"data": "Cc1ccc(-c2ccccc2)cc1", "format": "smiles"}],
            "search_mode": "exact",
            "group_by": "catalyst_solvent",
            "include_svg": False,
        },
    )
    assert resp.status_code == 200
    data = resp.json()
    assert data["total_hits"] == 2
    assert len(data["condition_groups"]) == 2
    assert data["condition_groups"][0]["max_yield_pct"] == 92.0
    assert data["condition_groups"][0]["count"] == 1

    # Grouping by 'none' returns empty condition_groups
    resp_none = client.post(
        "/api/v1/search",
        json={
            "reactants": [{"data": "O=C(O)c1ccccc1", "format": "smiles"}],
            "products": [{"data": "O=C(NCc1ccccc1)c1ccccc1", "format": "smiles"}],
            "group_by": "none",
            "include_svg": False,
        },
    )
    assert resp_none.status_code == 200
    assert resp_none.json()["condition_groups"] == []


def test_chemsketch_export_payload_and_mount(client: TestClient) -> None:
    # ChemSketch ExportPayload with 2 disconnected organic reactants drawn on one canvas
    mol = Chem.MolFromSmiles("Brc1ccccc1.OB(O)c1ccc(C)cc1")
    chemsketch_payload = {
        "smiles": "Brc1ccccc1.OB(O)c1ccc(C)cc1",
        "molfile": Chem.MolToMolBlock(mol),
        "sdf": "",
        "formula": "C13H14BBrO2",
        "molecularWeight": 292.96,
        "exactMass": 292.027,
        "name": "sketched_mixture",
        "json": "{}",
    }
    resp = client.post(
        "/api/v1/normalize",
        json={"structure": {"data": chemsketch_payload, "format": "json"}, "include_svg": False},
    )
    assert resp.status_code == 200
    mols = resp.json()["molecules"]
    assert len(mols) == 2
    smiles_set = {m["canonical_smiles"] for m in mols}
    assert smiles_set == {"Brc1ccccc1", "Cc1ccc(B(O)O)cc1"}

    # Verify bundled ChemSketch static app is served
    cs_resp = client.get("/chemsketch/")
    assert cs_resp.status_code == 200
    assert "text/html" in cs_resp.headers["content-type"]


def test_parse_reaction_canvas_arrow_split(client: TestClient) -> None:
    # Ethanol (x ~ 100)  --->  Acetaldehyde (x ~ 400) with reaction arrow at x: 200 -> 300
    graph = {
        "atoms": [
            # Reactant on left (ethanol: C-C-O)
            {"id": "r1", "element": "C", "x": 80, "y": 200, "charge": 0},
            {"id": "r2", "element": "C", "x": 120, "y": 200, "charge": 0},
            {"id": "r3", "element": "O", "x": 160, "y": 200, "charge": 0},
            # Product on right (acetaldehyde: C-C=O)
            {"id": "p1", "element": "C", "x": 380, "y": 200, "charge": 0},
            {"id": "p2", "element": "C", "x": 420, "y": 200, "charge": 0},
            {"id": "p3", "element": "O", "x": 460, "y": 200, "charge": 0},
        ],
        "bonds": [
            {"id": "b1", "from": "r1", "to": "r2", "order": 1, "stereo": "none"},
            {"id": "b2", "from": "r2", "to": "r3", "order": 1, "stereo": "none"},
            {"id": "b3", "from": "p1", "to": "p2", "order": 1, "stereo": "none"},
            {"id": "b4", "from": "p2", "to": "p3", "order": 2, "stereo": "none"},
        ],
        "annotations": [
            {
                "id": "arr1",
                "type": "arrow",
                "x1": 200,
                "y1": 200,
                "x2": 320,
                "y2": 200,
                "labelAbove": "DMP",
                "labelBelow": "DCM, rt",
            }
        ],
    }
    resp = client.post(
        "/api/v1/parse-reaction-canvas",
        json={"payload": graph, "include_svg": False},
    )
    assert resp.status_code == 200
    data = resp.json()
    assert data["has_arrow"] is True
    assert data["arrow_label_above"] == "DMP"
    assert data["arrow_label_below"] == "DCM, rt"
    assert [m["canonical_smiles"] for m in data["reactants"]] == ["CCO"]
    assert [m["canonical_smiles"] for m in data["products"]] == ["CC=O"]

    # Reverse arrow direction (right -> left): roles should flip automatically!
    graph["annotations"][0]["x1"] = 320
    graph["annotations"][0]["x2"] = 200
    resp_rev = client.post(
        "/api/v1/parse-reaction-canvas",
        json={"payload": graph, "include_svg": False},
    )
    assert resp_rev.status_code == 200
    data_rev = resp_rev.json()
    assert [m["canonical_smiles"] for m in data_rev["reactants"]] == ["CC=O"]
    assert [m["canonical_smiles"] for m in data_rev["products"]] == ["CCO"]


def test_novel_scaffold_reaction_core(client: TestClient) -> None:
    # Novel heterocyclic scaffold (6-bromoquinoline + pyridin-3-ylboronic acid -> biaryl)
    resp = client.post(
        "/api/v1/search",
        json={
            "reactants": [
                {"data": "Brc1ccc2ncccc2c1", "format": "smiles"},
                {"data": "OB(O)c1cccnc1", "format": "smiles"},
            ],
            "products": [{"data": "c1cncc(-c2ccc3ncccc3c2)c1", "format": "smiles"}],
            "search_mode": "auto",
            "min_similarity": 0.6,  # High Morgan threshold so pure similarity alone would miss
            "include_svg": False,
        },
    )
    assert resp.status_code == 200
    data = resp.json()
    assert data["detected_reaction_type"] == "Suzuki-Miyaura Cross-Coupling"
    assert data["total_hits"] >= 1
    assert data["hits"][0]["match_tier"] == "reaction_core"


def test_literature_condition_extraction_and_endpoint(client: TestClient, monkeypatch: pytest.MonkeyPatch) -> None:
    from app.literature_fallback import extract_condition_hints
    from app.models import LiteratureReference

    hints = extract_condition_hints(
        "The Suzuki-Miyaura coupling using Pd(OAc)2 and XPhos in toluene at 90 °C for 6 h afforded the biaryl in 94% yield."
    )
    assert any("94%" in h for h in hints)
    assert any("90" in h for h in hints)
    assert any("Pd(OAc)2" in h for h in hints)
    assert any("toluene" in h.lower() for h in hints)

    # Mock live Europe PMC call so unit tests run offline deterministically
    import app.main as main_mod

    def _fake_pmc(**_kwargs):
        return (
            '"Suzuki-Miyaura Cross-Coupling" AND (synthesis)',
            [
                LiteratureReference(
                    title="Mild Pd-Catalyzed Suzuki-Miyaura Coupling",
                    authors="Doe J",
                    journal="J. Org. Chem.",
                    year=2024,
                    doi="10.1021/example",
                    url="https://doi.org/10.1021/example",
                    extracted_conditions=hints,
                )
            ],
        )

    monkeypatch.setattr(main_mod, "search_europe_pmc_literature", _fake_pmc)
    resp = client.post(
        "/api/v1/literature-search",
        json={
            "reactants": [
                {"data": "Brc1ccccc1", "format": "smiles"},
                {"data": "OB(O)c1ccc(C)cc1", "format": "smiles"},
            ],
            "products": [{"data": "Cc1ccc(-c2ccccc2)cc1", "format": "smiles"}],
        },
    )
    assert resp.status_code == 200
    body = resp.json()
    assert body["detected_reaction_type"] == "Suzuki-Miyaura Cross-Coupling"
    assert len(body["references"]) == 1
    assert body["references"][0]["doi"] == "10.1021/example"





