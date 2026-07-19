from datetime import datetime, timezone

from rdkit import Chem

from chemapp.descriptors import calculate_properties
from chemapp.exporters import ExportMetadata, properties_csv, properties_json, sdf_block, summary_txt
from chemapp.standardization import standardize_molecule


def test_standardization_identifies_largest_fragment_without_silent_removal():
    mol = Chem.MolFromSmiles("CC[NH+](CC)CC.[Cl-]")
    result = standardize_molecule(mol, remove_salts=False)
    assert result.largest_fragment_smiles is not None
    assert not result.salt_removed
    assert "." in result.original_smiles


def test_export_generation_contains_metadata():
    mol = Chem.MolFromSmiles("CCO")
    standardized = standardize_molecule(mol)
    records = calculate_properties(standardized.standardized_mol)
    metadata = ExportMetadata(
        original_input="CCO",
        input_type="SMILES",
        original_smiles=standardized.original_smiles,
        standardized_smiles=standardized.standardized_smiles,
        calculation_timestamp=datetime.now(timezone.utc).isoformat(),
        warnings=["test warning"],
    )
    assert "Application version" not in properties_csv(records, metadata)
    assert "test warning" in properties_json(records, metadata)
    assert "ChemStructure Explorer" in summary_txt(records, metadata)
    assert "$$$$" in sdf_block(standardized.standardized_mol, metadata)

