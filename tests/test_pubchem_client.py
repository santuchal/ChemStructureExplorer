import pytest
import requests

from chemapp.pubchem_client import PubChemClient, PubChemError


class FakeResponse:
    def __init__(self, status_code=200, payload=None):
        self.status_code = status_code
        self._payload = payload or {}

    def raise_for_status(self):
        if self.status_code >= 400:
            raise requests.HTTPError(f"status {self.status_code}")

    def json(self):
        return self._payload


class FakeSession:
    def __init__(self, responses):
        self.responses = list(responses)
        self.urls = []

    def get(self, url, timeout):
        self.urls.append(url)
        response = self.responses.pop(0)
        if isinstance(response, Exception):
            raise response
        return response


def test_pubchem_response_parsing_and_url_encoding():
    payload = {
        "PropertyTable": {
            "Properties": [
                {
                    "CID": 702,
                    "IUPACName": "ethanol",
                    "CanonicalSMILES": "CCO",
                    "IsomericSMILES": "CCO",
                    "MolecularWeight": "46.069",
                    "MolecularFormula": "C2H6O",
                }
            ]
        }
    }
    session = FakeSession([FakeResponse(payload=payload)])
    client = PubChemClient(session=session)
    compounds = client.search_formula("C2H6O", limit=20)
    assert len(compounds) == 1
    assert compounds[0].cid == 702
    assert compounds[0].canonical_smiles == "CCO"
    assert "C2H6O" in session.urls[0]


def test_pubchem_timeout_becomes_user_facing_error():
    session = FakeSession([requests.Timeout("slow"), requests.Timeout("slow"), requests.Timeout("slow")])
    client = PubChemClient(session=session, retries=2, backoff_seconds=0)
    with pytest.raises(PubChemError):
        client.search_formula("C2H6O")

