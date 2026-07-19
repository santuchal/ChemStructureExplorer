import pytest
from rdkit import Chem

from chemapp.descriptors import calculate_properties, properties_to_dict


def test_ethanol_reference_descriptors():
    mol = Chem.MolFromSmiles("CCO")
    props = properties_to_dict(calculate_properties(mol))
    assert props["Molecular formula"] == "C2H6O"
    assert props["Exact molecular weight"] == pytest.approx(46.0419, abs=1e-3)
    assert props["Hydrogen-bond donors"] == 1
    assert props["Hydrogen-bond acceptors"] == 1
    assert props["Crippen logP"] == pytest.approx(-0.0014, abs=1e-3)

def test_inchi_and_inchikey_present():
    mol = Chem.MolFromSmiles("CC(=O)O")
    props = properties_to_dict(calculate_properties(mol))
    assert str(props["InChI"]).startswith("InChI=1S/")
    assert props["InChIKey"]

