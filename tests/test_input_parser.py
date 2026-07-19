from chemapp.input_parser import parse_smiles, validate_formula


def test_valid_smiles_ethanol():
    result = parse_smiles(" CCO ")
    assert result.ok
    assert result.canonical_smiles == "CCO"
    assert result.isomeric_smiles == "CCO"


def test_invalid_smiles_stops():
    result = parse_smiles("C1CC")
    assert not result.ok
    assert result.errors


def test_salt_warns_for_disconnected_fragments():
    result = parse_smiles("CC[NH+](CC)CC.[Cl-]")
    assert result.ok
    assert any("Disconnected" in warning for warning in result.warnings)


def test_formula_validation_accepts_organic_formula():
    result = validate_formula("C2H6O")
    assert result.ok
    assert result.elements == {"C": 2, "H": 6, "O": 1}


def test_formula_validation_rejects_malformed_formula():
    result = validate_formula("C2H6O+")
    assert not result.ok
    assert result.errors

