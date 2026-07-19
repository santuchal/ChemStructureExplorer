"""RDKit FilterCatalog structural alert detection."""

from __future__ import annotations

from dataclasses import dataclass, field, asdict

from rdkit import Chem
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams


CATALOG_SPECS = [
    ("PAINS", FilterCatalogParams.FilterCatalogs.PAINS),
    ("BRENK", FilterCatalogParams.FilterCatalogs.BRENK),
    ("NIH", FilterCatalogParams.FilterCatalogs.NIH),
    ("ZINC", FilterCatalogParams.FilterCatalogs.ZINC),
]


@dataclass(frozen=True)
class StructuralAlert:
    """A structural alert match with atom-level evidence."""

    catalog: str
    name: str
    smarts: str | None
    match_count: int
    matching_atom_indices: list[tuple[int, ...]] = field(default_factory=list)

    def as_dict(self) -> dict[str, object]:
        return asdict(self)


def _catalog(spec: object) -> FilterCatalog:
    params = FilterCatalogParams()
    params.AddCatalog(spec)
    return FilterCatalog(params)


def _matched_atom_index(pair: object) -> int | None:
    """Extract target-molecule atom indices across RDKit pair wrapper variants."""

    for attr in ("second", "atomIdx", "molAtomIdx", "trainIdx"):
        if hasattr(pair, attr):
            try:
                return int(getattr(pair, attr))
            except (TypeError, ValueError):
                return None
    try:
        return int(pair[1])
    except Exception:
        try:
            values = list(pair)
        except Exception:
            return None
        if len(values) >= 2:
            try:
                return int(values[1])
            except (TypeError, ValueError):
                return None
    return None


def detect_alerts(mol: Chem.Mol) -> list[StructuralAlert]:
    """Detect PAINS, BRENK, NIH, and ZINC alerts where supported by RDKit."""

    alerts: list[StructuralAlert] = []
    for catalog_name, spec in CATALOG_SPECS:
        try:
            catalog = _catalog(spec)
        except Exception:
            continue
        for entry in catalog.GetMatches(mol):
            name = entry.GetDescription()
            smarts = None
            matcher = entry.GetFilterMatches(mol)
            atom_matches: list[tuple[int, ...]] = []
            for filter_match in matcher:
                atom_indices = tuple(
                    sorted(
                        atom_idx
                        for atom_idx in (_matched_atom_index(pair) for pair in filter_match.atomPairs)
                        if atom_idx is not None
                    )
                )
                if atom_indices:
                    atom_matches.append(atom_indices)
            try:
                smarts = entry.GetProp("Scope") or None
            except Exception:
                smarts = None
            alerts.append(
                StructuralAlert(
                    catalog=catalog_name,
                    name=name,
                    smarts=smarts,
                    match_count=len(atom_matches) or 1,
                    matching_atom_indices=atom_matches,
                )
            )
    return alerts

