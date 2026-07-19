"""Input parsing and validation for SMILES and molecular formulas."""

from __future__ import annotations

import re
from dataclasses import dataclass, field

from rdkit import Chem

MAX_INPUT_LENGTH = 500

COMMON_ELEMENTS = {
    "H", "B", "C", "N", "O", "F", "P", "S", "Cl", "Br", "I", "Si", "Se",
    "Na", "K", "Li", "Mg", "Ca", "Zn", "Fe", "Cu", "Mn", "Co", "Ni", "Al",
    "As", "Sn", "Hg", "Pb", "Ag", "Au", "Pt", "Pd", "Ru", "Rh", "Ir", "Cr",
    "Mo", "W", "Ti", "V", "Ba", "Sr", "Cs", "Rb", "Bi",
}

ORGANIC_MEDCHEM_ELEMENTS = {
    "H", "B", "C", "N", "O", "F", "P", "S", "Cl", "Br", "I", "Si", "Se",
}


@dataclass(frozen=True)
class ParseResult:
    """Result of parsing a user-submitted molecule string."""

    mol: Chem.Mol | None
    original_input: str
    canonical_smiles: str | None = None
    isomeric_smiles: str | None = None
    errors: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)

    @property
    def ok(self) -> bool:
        return self.mol is not None and not self.errors


@dataclass(frozen=True)
class FormulaValidation:
    """Validation result for a molecular formula."""

    formula: str
    elements: dict[str, int]
    errors: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)

    @property
    def ok(self) -> bool:
        return not self.errors


def parse_smiles(text: str) -> ParseResult:
    """Parse, sanitize, and validate a SMILES string without changing it silently."""

    raw = text or ""
    smiles = raw.strip()
    errors: list[str] = []
    warnings: list[str] = []

    if not smiles:
        return ParseResult(None, raw, errors=["Enter a SMILES string."])
    if len(smiles) > MAX_INPUT_LENGTH:
        return ParseResult(None, raw, errors=[f"Input exceeds {MAX_INPUT_LENGTH} characters."])

    try:
        mol = Chem.MolFromSmiles(smiles, sanitize=False)
    except Exception as exc:  # RDKit can throw parser exceptions for malformed tokens.
        return ParseResult(None, raw, errors=[f"SMILES parser error: {exc}"])

    if mol is None:
        return ParseResult(None, raw, errors=["RDKit could not parse the SMILES string."])

    try:
        Chem.SanitizeMol(mol)
    except Exception as exc:
        msg = str(exc)
        if "valence" in msg.lower():
            errors.append(f"Invalid valence during sanitization: {msg}")
        elif "aromatic" in msg.lower() or "kekul" in msg.lower():
            errors.append(f"Aromaticity/kekulization problem during sanitization: {msg}")
        else:
            errors.append(f"RDKit sanitization failed: {msg}")
        return ParseResult(None, raw, errors=errors)

    fragments = Chem.GetMolFrags(mol, asMols=False, sanitizeFrags=False)
    if len(fragments) > 1:
        warnings.append(
            f"Disconnected structure detected ({len(fragments)} fragments); salts or mixtures may be present."
        )

    stereo = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
    unspecified = [idx for idx, label in stereo if label == "?"]
    if unspecified:
        warnings.append(f"{len(unspecified)} stereocentre(s) are present but unspecified.")

    possible = Chem.FindPotentialStereo(mol)
    if possible and not stereo:
        warnings.append("Potential stereochemistry was detected but not explicitly assigned.")

    canonical = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=False)
    isomeric = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
    return ParseResult(mol, raw, canonical, isomeric, errors, warnings)


def validate_formula(text: str) -> FormulaValidation:
    """Validate a formula before it is resolved through PubChem."""

    raw = text or ""
    formula = raw.strip()
    errors: list[str] = []
    warnings: list[str] = []
    elements: dict[str, int] = {}

    if not formula:
        return FormulaValidation(formula, elements, errors=["Enter a molecular formula."])
    if len(formula) > 120:
        return FormulaValidation(formula, elements, errors=["Formula is unreasonably long."])
    if any(ch in formula for ch in "()[]{}+-= "):
        errors.append("Use a neutral formula such as C2H6O; parentheses, charges, salts, and spaces are not supported.")
    if not re.fullmatch(r"(?:[A-Z][a-z]?\d*)+", formula):
        errors.append("Formula must be a sequence of element symbols and optional integer counts, for example C8H10N4O2.")
        return FormulaValidation(formula, elements, errors, warnings)

    consumed = ""
    for match in re.finditer(r"([A-Z][a-z]?)(\d*)", formula):
        symbol, count_text = match.groups()
        consumed += match.group(0)
        if symbol not in COMMON_ELEMENTS:
            errors.append(f"Unsupported or unknown element symbol: {symbol}.")
            continue
        count = int(count_text) if count_text else 1
        if count <= 0:
            errors.append(f"Element {symbol} has a non-positive atom count.")
        if count > 500:
            errors.append(f"Element {symbol} has an unreasonably high atom count.")
        elements[symbol] = elements.get(symbol, 0) + count

    if consumed != formula:
        errors.append("Formula contains malformed segments.")
    if elements and "C" not in elements:
        warnings.append("No carbon atoms were found; this app is optimized for organic and medicinal chemistry molecules.")
    unusual = sorted(set(elements) - ORGANIC_MEDCHEM_ELEMENTS)
    if unusual:
        warnings.append(f"Unusual element(s) for organic/medicinal chemistry: {', '.join(unusual)}.")

    return FormulaValidation(formula, elements, errors, warnings)

