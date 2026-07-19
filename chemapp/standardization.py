"""Transparent RDKit molecular standardization helpers."""

from __future__ import annotations

from dataclasses import dataclass, field

from rdkit import Chem
from rdkit.Chem.MolStandardize import rdMolStandardize


@dataclass(frozen=True)
class StandardizationResult:
    """Standardization output while preserving the original molecule."""

    original_mol: Chem.Mol
    standardized_mol: Chem.Mol
    original_smiles: str
    standardized_smiles: str
    largest_fragment_smiles: str | None
    salt_removed: bool
    tautomer_canonicalized: bool
    warnings: list[str] = field(default_factory=list)
    steps: list[str] = field(default_factory=list)


def standardize_molecule(
    mol: Chem.Mol,
    *,
    remove_salts: bool = False,
    canonicalize_tautomer: bool = False,
) -> StandardizationResult:
    """Normalize, reionize, and optionally fragment-strip or tautomer-canonicalize a molecule."""

    original = Chem.Mol(mol)
    working = Chem.Mol(mol)
    warnings: list[str] = []
    steps: list[str] = []

    original_smiles = Chem.MolToSmiles(original, canonical=True, isomericSmiles=True)

    fragments = Chem.GetMolFrags(working, asMols=True, sanitizeFrags=True)
    largest_fragment_smiles: str | None = None
    salt_removed = False
    if len(fragments) > 1:
        warnings.append(
            f"Disconnected molecule detected ({len(fragments)} fragments). The submitted structure is preserved."
        )
        largest = rdMolStandardize.LargestFragmentChooser(preferOrganic=True).choose(working)
        largest_fragment_smiles = Chem.MolToSmiles(largest, canonical=True, isomericSmiles=True)
        steps.append(f"Identified largest organic fragment: {largest_fragment_smiles}")
        if remove_salts:
            working = largest
            salt_removed = True
            steps.append("Salt/counterion fragments removed by explicit option.")

    normalizer = rdMolStandardize.Normalizer()
    working = normalizer.normalize(working)
    steps.append("Normalized functional groups with RDKit MolStandardize.")

    try:
        reionizer = rdMolStandardize.Reionizer()
        working = reionizer.reionize(working)
        steps.append("Applied RDKit reionization.")
    except Exception as exc:
        warnings.append(f"Reionization skipped: {exc}")

    tautomer_canonicalized = False
    if canonicalize_tautomer:
        try:
            enumerator = rdMolStandardize.TautomerEnumerator()
            working = enumerator.Canonicalize(working)
            tautomer_canonicalized = True
            steps.append("Canonicalized tautomer by explicit option.")
        except Exception as exc:
            warnings.append(f"Tautomer canonicalization skipped: {exc}")

    Chem.SanitizeMol(working)
    standardized_smiles = Chem.MolToSmiles(working, canonical=True, isomericSmiles=True)
    if standardized_smiles != original_smiles:
        warnings.append("Standardized SMILES differs from the submitted structure; both are shown.")

    return StandardizationResult(
        original_mol=original,
        standardized_mol=working,
        original_smiles=original_smiles,
        standardized_smiles=standardized_smiles,
        largest_fragment_smiles=largest_fragment_smiles,
        salt_removed=salt_removed,
        tautomer_canonicalized=tautomer_canonicalized,
        warnings=warnings,
        steps=steps,
    )

