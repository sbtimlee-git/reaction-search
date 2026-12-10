from __future__ import annotations

from contextlib import asynccontextmanager
from pathlib import Path
from fastapi import FastAPI, HTTPException
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import FileResponse
from fastapi.staticfiles import StaticFiles

from app.chemistry import (
    StructureParseError,
    mol_to_svg,
    parse_chemsketch_reaction_canvas,
    standardize_input,
)
from app.config import BASE_DIR, DB_PATH
from app.database import get_db_stats, init_db
from app.literature_fallback import search_europe_pmc_literature
from app.models import (
    DatabaseStats,
    LiteratureSearchRequest,
    LiteratureSearchResponse,
    NormalizedMolecule,
    NormalizeRequest,
    NormalizeResponse,
    ParseReactionCanvasRequest,
    ParseReactionCanvasResponse,
    ReactionHit,
    SearchRequest,
    SearchResponse,
)
from app.reaction_classifier import classify_transformation
from app.search_engine import (
    get_reaction_by_id,
    group_hits_by_condition,
    invalidate_index_cache,
    search_reactions,
)


@asynccontextmanager
async def lifespan(_app: FastAPI):
    init_db(DB_PATH)
    yield


app = FastAPI(
    title="Reaction Condition & Result Search API",
    description=(
        "Backend for searching organic reaction conditions and results "
        "from Starting Material + Product inputs (SMILES, Molfile V2000/V3000, SDF, Custom Graph JSON), "
        "with 3-tier search and condition grouping."
    ),
    version="0.2.0",
    lifespan=lifespan,
)

# Allow custom structure editor frontends on any local/dev origin to call the API
app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
)

STATIC_DIR = BASE_DIR / "static"
CHEMSKETCH_DIR = STATIC_DIR / "chemsketch"
if CHEMSKETCH_DIR.exists():
    app.mount("/chemsketch", StaticFiles(directory=str(CHEMSKETCH_DIR), html=True), name="chemsketch")
if STATIC_DIR.exists():
    app.mount("/static", StaticFiles(directory=str(STATIC_DIR)), name="static")


@app.get("/", include_in_schema=False)
def root() -> FileResponse:
    index_path = STATIC_DIR / "index.html"
    if not index_path.exists():
        raise HTTPException(status_code=404, detail="Web UI not found.")
    return FileResponse(str(index_path))


@app.get("/api/v1/health")
def health() -> dict[str, str]:
    return {"status": "ok"}


@app.get("/api/v1/stats", response_model=DatabaseStats)
def stats() -> DatabaseStats:
    return DatabaseStats(**get_db_stats(DB_PATH))


@app.post("/api/v1/cache/refresh")
def refresh_cache() -> dict[str, str]:
    invalidate_index_cache(DB_PATH)
    return {"status": "cache_invalidated"}


@app.post("/api/v1/normalize", response_model=NormalizeResponse)
def normalize_structure(req: NormalizeRequest) -> NormalizeResponse:
    try:
        std_mols = standardize_input(req.structure.data, req.structure.format)
    except StructureParseError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except Exception as exc:
        raise HTTPException(status_code=400, detail=f"Failed to parse structure: {exc}") from exc

    results = [
        NormalizedMolecule(
            canonical_smiles=m.canonical_smiles,
            canonical_smiles_no_stereo=m.canonical_smiles_no_stereo,
            inchikey=m.inchikey,
            inchikey_14=m.inchikey_14,
            formula=m.formula,
            molecular_weight=m.molecular_weight,
            detected_format=m.detected_format,
            svg=mol_to_svg(m.mol) if req.include_svg else None,
        )
        for m in std_mols
    ]
    return NormalizeResponse(molecules=results)


@app.post("/api/v1/parse-reaction-canvas", response_model=ParseReactionCanvasResponse)
def parse_reaction_canvas(req: ParseReactionCanvasRequest) -> ParseReactionCanvasResponse:
    try:
        has_arrow, label_above, label_below, reactants, products = parse_chemsketch_reaction_canvas(
            req.payload
        )
    except StructureParseError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except Exception as exc:
        raise HTTPException(status_code=400, detail=f"Failed to parse reaction canvas: {exc}") from exc

    def _to_norm(m) -> NormalizedMolecule:
        return NormalizedMolecule(
            canonical_smiles=m.canonical_smiles,
            canonical_smiles_no_stereo=m.canonical_smiles_no_stereo,
            inchikey=m.inchikey,
            inchikey_14=m.inchikey_14,
            formula=m.formula,
            molecular_weight=m.molecular_weight,
            detected_format=m.detected_format,
            svg=mol_to_svg(m.mol, width=180, height=110) if req.include_svg else None,
        )

    return ParseReactionCanvasResponse(
        has_arrow=has_arrow,
        arrow_label_above=label_above,
        arrow_label_below=label_below,
        reactants=[_to_norm(m) for m in reactants],
        products=[_to_norm(m) for m in products],
    )


@app.post("/api/v1/search", response_model=SearchResponse)
def search(req: SearchRequest) -> SearchResponse:
    if not req.reactants and not req.products:
        raise HTTPException(
            status_code=400,
            detail="At least one reactant (starting material) or product must be provided.",
        )

    query_reactants = []
    query_products = []
    try:
        for item in req.reactants:
            query_reactants.extend(standardize_input(item.data, item.format))
        for item in req.products:
            query_products.extend(standardize_input(item.data, item.format))
    except StructureParseError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except Exception as exc:
        raise HTTPException(status_code=400, detail=f"Failed to parse input structure: {exc}") from exc

    detected_rxn_type = (
        classify_transformation([m.mol for m in query_reactants], [m.mol for m in query_products])
        if (query_reactants and query_products)
        else None
    )

    hits = search_reactions(
        query_reactants=query_reactants,
        query_products=query_products,
        search_mode=req.search_mode,
        ignore_stereo=req.ignore_stereo,
        min_similarity=req.min_similarity,
        filters=req.filters,
        limit=req.limit,
        include_svg=req.include_svg,
        db_path=DB_PATH,
    )
    condition_groups = group_hits_by_condition(hits, group_by=req.group_by)

    lit_query = None
    lit_refs = []
    if req.include_literature:
        lit_query, lit_refs = search_europe_pmc_literature(
            reactant_smiles=[m.canonical_smiles for m in query_reactants],
            product_smiles=[m.canonical_smiles for m in query_products],
            detected_reaction_type=detected_rxn_type,
            limit=6,
        )

    return SearchResponse(
        query_reactants=[
            NormalizedMolecule(
                canonical_smiles=m.canonical_smiles,
                canonical_smiles_no_stereo=m.canonical_smiles_no_stereo,
                inchikey=m.inchikey,
                inchikey_14=m.inchikey_14,
                formula=m.formula,
                molecular_weight=m.molecular_weight,
                detected_format=m.detected_format,
                svg=mol_to_svg(m.mol, width=180, height=110) if req.include_svg else None,
            )
            for m in query_reactants
        ],
        query_products=[
            NormalizedMolecule(
                canonical_smiles=m.canonical_smiles,
                canonical_smiles_no_stereo=m.canonical_smiles_no_stereo,
                inchikey=m.inchikey,
                inchikey_14=m.inchikey_14,
                formula=m.formula,
                molecular_weight=m.molecular_weight,
                detected_format=m.detected_format,
                svg=mol_to_svg(m.mol, width=180, height=110) if req.include_svg else None,
            )
            for m in query_products
        ],
        detected_reaction_type=detected_rxn_type,
        total_hits=len(hits),
        hits=hits,
        condition_groups=condition_groups,
        literature_query=lit_query,
        literature_references=lit_refs,
    )


@app.post("/api/v1/literature-search", response_model=LiteratureSearchResponse)
def literature_search(req: LiteratureSearchRequest) -> LiteratureSearchResponse:
    query_reactants = []
    query_products = []
    try:
        for item in req.reactants:
            query_reactants.extend(standardize_input(item.data, item.format))
        for item in req.products:
            query_products.extend(standardize_input(item.data, item.format))
    except StructureParseError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except Exception as exc:
        raise HTTPException(status_code=400, detail=f"Failed to parse input structure: {exc}") from exc

    detected = req.detected_reaction_type or (
        classify_transformation([m.mol for m in query_reactants], [m.mol for m in query_products])
        if (query_reactants and query_products)
        else None
    )
    query, refs = search_europe_pmc_literature(
        reactant_smiles=[m.canonical_smiles for m in query_reactants],
        product_smiles=[m.canonical_smiles for m in query_products],
        detected_reaction_type=detected,
        limit=req.limit,
    )
    return LiteratureSearchResponse(
        query=query,
        detected_reaction_type=detected,
        references=refs,
    )


@app.get("/api/v1/reactions/{reaction_id}", response_model=ReactionHit)
def get_reaction(reaction_id: str, include_svg: bool = True) -> ReactionHit:
    hit = get_reaction_by_id(reaction_id, include_svg=include_svg, db_path=DB_PATH)
    if hit is None:
        raise HTTPException(status_code=404, detail=f"Reaction '{reaction_id}' not found.")
    return hit
