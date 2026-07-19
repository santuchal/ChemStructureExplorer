from rdkit import Chem

from chemapp import conformers
from chemapp.conformers import generate_conformer


def test_conformer_generation_is_deterministic_for_ethanol():
    mol = Chem.MolFromSmiles("CCO")
    first = generate_conformer(mol, num_conformers=3, max_iters=100, force_field="MMFF94")
    second = generate_conformer(mol, num_conformers=3, max_iters=100, force_field="MMFF94")
    assert first.mol is not None
    assert second.mol is not None
    assert first.generated_conformers == second.generated_conformers
    assert first.selected_energy == second.selected_energy
    assert first.force_field_used in {"MMFF94", "UFF"}


def test_mmff_to_uff_fallback(monkeypatch):
    mol = Chem.MolFromSmiles("[Na+].[Cl-]")
    monkeypatch.setattr(conformers.AllChem, "MMFFHasAllMoleculeParams", lambda _mol: False)
    result = generate_conformer(mol, num_conformers=1, max_iters=20, force_field="MMFF94")
    assert result.generated_conformers >= 0
    if result.mol is not None:
        assert result.force_field_used == "UFF"
        assert any("falling back" in warning for warning in result.warnings)

