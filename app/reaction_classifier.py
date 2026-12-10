from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

from rdkit import Chem, DataStructs
from rdkit.Chem import AllChem, rdChemReactions


@dataclass(frozen=True)
class TransformationRule:
    name: str
    reactant_smarts: tuple[str, ...]
    product_smarts: tuple[str, ...]
    absent_in_product_smarts: tuple[str, ...] = ()


# Curated organic functional-group transformation rules (ordered from most specific to general)
_TRANSFORMATION_RULES: tuple[TransformationRule, ...] = (
    TransformationRule(
        name="Suzuki-Miyaura Cross-Coupling",
        reactant_smarts=("[c][Br,I,Cl]", "[B]([O,C])[O,C]"),
        product_smarts=("c-c",),
        absent_in_product_smarts=("[B]([O,C])[O,C]",),
    ),
    TransformationRule(
        name="Sonogashira Coupling",
        reactant_smarts=("[c][Br,I,Cl]", "[CX2]#[CH]"),
        product_smarts=("c-C#C",),
    ),
    TransformationRule(
        name="Mizoroki-Heck Reaction",
        reactant_smarts=("[c][Br,I,Cl]", "[CX3]=[CH2]"),
        product_smarts=("c-C=C",),
    ),
    TransformationRule(
        name="Buchwald-Hartwig C-N Coupling",
        reactant_smarts=("[c][Br,I,Cl]", "[NX3;H2,H1;!$(NC=O)]"),
        product_smarts=("c-[NX3;!$(NC=O)]",),
    ),
    TransformationRule(
        name="Amide Coupling",
        reactant_smarts=("[CX3](=O)[OX2H1]", "[NX3;H2,H1;!$(NC=O)]"),
        product_smarts=("[CX3](=O)[NX3]",),
    ),
    TransformationRule(
        name="Esterification",
        reactant_smarts=("[CX3](=O)[OX2H1]", "[OX2H1][CX4]"),
        product_smarts=("[CX3](=O)[OX2][CX4]",),
    ),
    TransformationRule(
        name="Boc Deprotection",
        reactant_smarts=("CC(C)(C)OC(=O)[NX3]",),
        product_smarts=("[NX3;H2,H1]",),
        absent_in_product_smarts=("CC(C)(C)OC(=O)[NX3]",),
    ),
    TransformationRule(
        name="Reductive Amination",
        reactant_smarts=("[CX3H1,CX3](=O)[#6]", "[NX3;H2,H1;!$(NC=O)]"),
        product_smarts=("[CX4]-[NX3;!$(NC=O)]",),
        absent_in_product_smarts=("[CX3H1](=O)",),
    ),
    TransformationRule(
        name="Nitro Reduction",
        reactant_smarts=("[$([NX3](=O)=O),$([NX3+](=O)[O-])]",),
        product_smarts=("[NX3H2]",),
        absent_in_product_smarts=("[$([NX3](=O)=O),$([NX3+](=O)[O-])]",),
    ),
    TransformationRule(
        name="Alcohol Oxidation",
        reactant_smarts=("[CX4;H2,H1][OX2H1]",),
        product_smarts=("[CX3](=O)[#6,#1]",),
        absent_in_product_smarts=("[CX4;H2,H1][OX2H1]",),
    ),
    TransformationRule(
        name="Carbonyl Reduction",
        reactant_smarts=("[CX3](=O)[#6,#1]",),
        product_smarts=("[CX4;H2,H1][OX2H1]",),
        absent_in_product_smarts=("[CX3](=O)[#6,#1]",),
    ),
    TransformationRule(
        name="Grignard / Organometallic Addition",
        reactant_smarts=("[CX3](=O)", "[#6][Mg,Li]"),
        product_smarts=("[CX4][OX2H1]",),
    ),
)

_COMPILED_RULES: list[tuple[str, list[Chem.Mol], list[Chem.Mol], list[Chem.Mol]]] = []
for _rule in _TRANSFORMATION_RULES:
    _r_pats = [Chem.MolFromSmarts(s) for s in _rule.reactant_smarts]
    _p_pats = [Chem.MolFromSmarts(s) for s in _rule.product_smarts]
    _abs_pats = [Chem.MolFromSmarts(s) for s in _rule.absent_in_product_smarts]
    if all(_r_pats) and all(_p_pats) and all(_abs_pats):
        _COMPILED_RULES.append((_rule.name, _r_pats, _p_pats, _abs_pats))


def classify_transformation(
    reactant_mols: list[Chem.Mol],
    product_mols: list[Chem.Mol],
) -> Optional[str]:
    """Identify the organic reaction transformation class from reactant and product RDKit Mols."""
    if not reactant_mols or not product_mols:
        return None

    for name, r_pats, p_pats, abs_pats in _COMPILED_RULES:
        if not all(any(rm.HasSubstructMatch(pat) for rm in reactant_mols) for pat in r_pats):
            continue
        if not all(any(pm.HasSubstructMatch(pat) for pm in product_mols) for pat in p_pats):
            continue
        if abs_pats and any(any(pm.HasSubstructMatch(pat) for pm in product_mols) for pat in abs_pats):
            continue
        return name
    return None


def compute_reaction_diff_fp(
    reactant_smiles: list[str],
    product_smiles: list[str],
) -> Optional[DataStructs.UIntSparseIntVect]:
    """Compute RDKit Reaction Difference Fingerprint capturing the bond/functional-group change."""
    if not reactant_smiles or not product_smiles:
        return None
    rxn_smiles = f"{'.'.join(reactant_smiles)}>>{'.'.join(product_smiles)}"
    try:
        rxn = AllChem.ReactionFromSmarts(rxn_smiles, useSmiles=True)
        if rxn is None:
            return None
        return rdChemReactions.CreateDifferenceFingerprintForReaction(rxn)
    except Exception:
        return None
