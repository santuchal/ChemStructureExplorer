from rdkit import Chem

from chemapp.descriptors import calculate_properties, properties_to_dict
from chemapp.druglikeness import evaluate_druglikeness


def test_lipinski_counts_ethanol():
    props = properties_to_dict(calculate_properties(Chem.MolFromSmiles("CCO")))
    criteria = evaluate_druglikeness(props)
    lipinski = [item for item in criteria if item.filter_name == "Lipinski Rule of Five"]
    violations = [item for item in lipinski if item.criterion == "Total violations"][0]
    assert violations.value == 0
    assert all(item.within_guideline for item in lipinski)

