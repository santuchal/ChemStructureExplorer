"""Download/export helpers for molecular structures and reports."""

from __future__ import annotations

import csv
import json
from dataclasses import asdict, dataclass, field
from io import StringIO
from typing import Any

from rdkit import Chem, rdBase

from chemapp import APP_VERSION, DEVELOPER_EMAIL, DEVELOPER_NAME
from chemapp.conformers import mol_to_xyz_block
from chemapp.descriptors import PropertyRecord


@dataclass(frozen=True)
class ExportMetadata:
    """Metadata included in descriptor and structure exports."""

    original_input: str
    input_type: str
    original_smiles: str | None
    standardized_smiles: str | None
    calculation_timestamp: str
    force_field: str | None = None
    conformer_settings: dict[str, Any] = field(default_factory=dict)
    warnings: list[str] = field(default_factory=list)
    rdkit_version: str = rdBase.rdkitVersion
    application_version: str = APP_VERSION
    developer_name: str = DEVELOPER_NAME
    developer_email: str = DEVELOPER_EMAIL


def properties_csv(records: list[PropertyRecord], metadata: ExportMetadata) -> str:
    """Serialize properties and metadata to CSV."""

    output = StringIO()
    writer = csv.writer(output)
    writer.writerow(["Metadata", "Value"])
    for key, value in asdict(metadata).items():
        writer.writerow([key, json.dumps(value) if isinstance(value, (dict, list)) else value])
    writer.writerow([])
    writer.writerow(["Group", "Property", "Value", "Unit", "Typical guideline or reference range", "Interpretation", "Calculation source"])
    for record in records:
        writer.writerow([
            record.group,
            record.property,
            record.value,
            record.unit,
            record.guideline,
            record.interpretation,
            record.source,
        ])
    return output.getvalue()


def properties_json(records: list[PropertyRecord], metadata: ExportMetadata) -> str:
    """Serialize properties and metadata to JSON."""

    payload = {
        "metadata": asdict(metadata),
        "properties": [record.as_dict() for record in records],
    }
    return json.dumps(payload, indent=2, sort_keys=True)


def summary_txt(records: list[PropertyRecord], metadata: ExportMetadata) -> str:
    """Build a human-readable molecule summary."""

    lookup = {record.property: record.value for record in records}
    lines = [
        "ChemStructure Explorer Molecule Summary",
        f"Application version: {metadata.application_version}",
        f"Developer: {metadata.developer_name} <{metadata.developer_email}>",
        f"RDKit version: {metadata.rdkit_version}",
        f"Timestamp: {metadata.calculation_timestamp}",
        f"Input type: {metadata.input_type}",
        f"Original input: {metadata.original_input}",
        f"Original SMILES: {metadata.original_smiles}",
        f"Standardized SMILES: {metadata.standardized_smiles}",
        "",
        f"Canonical SMILES: {lookup.get('Canonical SMILES')}",
        f"Isomeric SMILES: {lookup.get('Isomeric SMILES')}",
        f"Molecular formula: {lookup.get('Molecular formula')}",
        f"Exact molecular weight: {lookup.get('Exact molecular weight')} Da",
        f"InChI: {lookup.get('InChI')}",
        f"InChIKey: {lookup.get('InChIKey')}",
        "",
        "Warnings:",
    ]
    lines.extend(metadata.warnings or ["None"])
    return "\n".join(str(line) for line in lines) + "\n"


def mol_block(mol: Chem.Mol) -> str:
    """Serialize a molecule to V2000 MOL text."""

    return Chem.MolToMolBlock(mol)


def sdf_block(mol: Chem.Mol, metadata: ExportMetadata) -> str:
    """Serialize a molecule to SDF text with metadata properties."""

    export_mol = Chem.Mol(mol)
    for key, value in asdict(metadata).items():
        export_mol.SetProp(str(key), json.dumps(value) if isinstance(value, (dict, list)) else str(value))
    return Chem.MolToMolBlock(export_mol) + "\n$$$$\n"


def pdb_block(mol: Chem.Mol) -> str:
    """Serialize a 3D molecule to PDB text."""

    return Chem.MolToPDBBlock(mol)


def xyz_block(mol: Chem.Mol) -> str:
    """Serialize a 3D molecule to XYZ text."""

    return mol_to_xyz_block(mol)

