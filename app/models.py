from __future__ import annotations

from typing import Any, Literal, Optional, Union
from pydantic import BaseModel, Field


InputFormat = Literal["auto", "smiles", "molfile", "sdf", "json"]
SearchMode = Literal["auto", "exact", "substructure", "reaction_core", "similarity"]
MatchTier = Literal["exact", "substructure", "reaction_core", "similarity"]


class StructureInput(BaseModel):
    """Single chemical structure input supporting SMILES, Molfile V2000, SDF, or custom Graph JSON."""

    data: Union[str, dict[str, Any]] = Field(
        ...,
        description="Structure payload: SMILES string, Molfile V2000/V3000 block, SDF string, or custom atoms/bonds JSON object.",
    )
    format: InputFormat = Field(
        default="auto",
        description="Input format. 'auto' detects SMILES, Molfile/SDF, or Graph JSON automatically.",
    )


class NormalizeRequest(BaseModel):
    structure: StructureInput
    include_svg: bool = True


class NormalizedMolecule(BaseModel):
    canonical_smiles: str
    canonical_smiles_no_stereo: str
    inchikey: str
    inchikey_14: str
    formula: str
    molecular_weight: float
    detected_format: str
    svg: Optional[str] = None


class NormalizeResponse(BaseModel):
    molecules: list[NormalizedMolecule]


class ParseReactionCanvasRequest(BaseModel):
    payload: dict[str, Any] = Field(
        ...,
        description="ChemSketch ExportPayload ({molfile, smiles, json}) or raw MoleculeGraph ({atoms, bonds, annotations}).",
    )
    include_svg: bool = True


class ParseReactionCanvasResponse(BaseModel):
    has_arrow: bool
    arrow_label_above: Optional[str] = None
    arrow_label_below: Optional[str] = None
    reactants: list[NormalizedMolecule] = Field(default_factory=list)
    products: list[NormalizedMolecule] = Field(default_factory=list)


class SearchFilters(BaseModel):
    min_yield: Optional[float] = Field(default=None, ge=0, le=100)
    max_temp_c: Optional[float] = None
    solvent: Optional[str] = None
    catalyst: Optional[str] = None
    dataset: Optional[str] = None


GroupByMode = Literal["catalyst_solvent", "catalyst", "solvent", "none"]


class SearchRequest(BaseModel):
    reactants: list[StructureInput] = Field(default_factory=list)
    products: list[StructureInput] = Field(default_factory=list)
    search_mode: SearchMode = "auto"
    ignore_stereo: bool = True
    min_similarity: float = Field(default=0.35, ge=0.0, le=1.0)
    filters: Optional[SearchFilters] = None
    limit: int = Field(default=50, ge=1, le=500)
    include_svg: bool = True
    group_by: GroupByMode = "catalyst_solvent"
    include_literature: bool = False


class ChemicalComponent(BaseModel):
    name: Optional[str] = None
    smiles: Optional[str] = None


class ReactionConditions(BaseModel):
    catalysts: list[ChemicalComponent] = Field(default_factory=list)
    reagents: list[ChemicalComponent] = Field(default_factory=list)
    solvents: list[ChemicalComponent] = Field(default_factory=list)
    temperature_c: Optional[float] = None
    time_h: Optional[float] = None
    atmosphere: Optional[str] = None


class ReactionHit(BaseModel):
    id: str
    dataset_name: str
    match_tier: MatchTier
    score: float
    reactant_similarity: Optional[float] = None
    product_similarity: Optional[float] = None
    reaction_diff_similarity: Optional[float] = None
    reaction_smiles: str
    reaction_type: Optional[str] = None
    reactants: list[str]
    products: list[str]
    conditions: ReactionConditions
    yield_pct: Optional[float] = None
    source_type: Optional[str] = None
    source_id: Optional[str] = None
    source_url: Optional[str] = None
    procedure_text: Optional[str] = None
    reaction_svg: Optional[str] = None


class ConditionGroup(BaseModel):
    group_key: str
    label: str
    catalysts: list[str] = Field(default_factory=list)
    solvents: list[str] = Field(default_factory=list)
    reagents: list[str] = Field(default_factory=list)
    count: int
    best_match_tier: MatchTier
    best_score: float
    avg_yield_pct: Optional[float] = None
    max_yield_pct: Optional[float] = None
    min_yield_pct: Optional[float] = None
    avg_temp_c: Optional[float] = None
    avg_time_h: Optional[float] = None
    reaction_ids: list[str]
    representative_hit: ReactionHit


class LiteratureReference(BaseModel):
    title: str
    authors: Optional[str] = None
    journal: Optional[str] = None
    year: Optional[int] = None
    doi: Optional[str] = None
    pmid: Optional[str] = None
    url: Optional[str] = None
    abstract_snippet: Optional[str] = None
    extracted_conditions: list[str] = Field(default_factory=list)


class LiteratureSearchRequest(BaseModel):
    reactants: list[StructureInput] = Field(default_factory=list)
    products: list[StructureInput] = Field(default_factory=list)
    detected_reaction_type: Optional[str] = None
    limit: int = Field(default=8, ge=1, le=25)


class LiteratureSearchResponse(BaseModel):
    query: str
    detected_reaction_type: Optional[str] = None
    references: list[LiteratureReference] = Field(default_factory=list)


class SearchResponse(BaseModel):
    query_reactants: list[NormalizedMolecule]
    query_products: list[NormalizedMolecule]
    detected_reaction_type: Optional[str] = None
    total_hits: int
    hits: list[ReactionHit]
    condition_groups: list[ConditionGroup] = Field(default_factory=list)
    literature_query: Optional[str] = None
    literature_references: list[LiteratureReference] = Field(default_factory=list)


class DatabaseStats(BaseModel):
    total_reactions: int
    total_participants: int
    datasets: dict[str, int]
