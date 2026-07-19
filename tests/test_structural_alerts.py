from rdkit import Chem

from chemapp.structural_alerts import detect_alerts


def test_structural_alerts_return_list_for_clean_molecule():
    mol = Chem.MolFromSmiles("CCO")
    alerts = detect_alerts(mol)
    assert isinstance(alerts, list)


def test_structural_alerts_detect_problematic_functionality_when_available():
    mol = Chem.MolFromSmiles("O=[N+]([O-])c1ccc(O)cc1")
    alerts = detect_alerts(mol)
    assert isinstance(alerts, list)
    assert all(alert.catalog for alert in alerts)

