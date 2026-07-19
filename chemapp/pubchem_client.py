"""PubChem PUG REST client used only for resolving molecular formulas."""

from __future__ import annotations

import logging
import time
from dataclasses import dataclass
from typing import Any
from urllib.parse import quote

import requests

LOGGER = logging.getLogger(__name__)
PUBCHEM_BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
PROPERTY_FIELDS = (
    "IUPACName,CanonicalSMILES,IsomericSMILES,MolecularWeight,MolecularFormula"
)


class PubChemError(RuntimeError):
    """User-facing PubChem integration failure."""


@dataclass(frozen=True)
class PubChemCompound:
    """Candidate compound returned from a molecular-formula PubChem query."""

    cid: int
    name: str
    canonical_smiles: str
    isomeric_smiles: str
    molecular_weight: float | None
    molecular_formula: str

    @classmethod
    def from_record(cls, record: dict[str, Any]) -> "PubChemCompound":
        try:
            cid = int(record["CID"])
        except (KeyError, TypeError, ValueError) as exc:
            raise PubChemError("PubChem returned a candidate without a valid CID.") from exc
        canonical = str(record.get("CanonicalSMILES") or record.get("ConnectivitySMILES") or record.get("SMILES") or "").strip()
        isomeric = str(record.get("IsomericSMILES") or record.get("SMILES") or canonical).strip()
        formula = str(record.get("MolecularFormula") or "").strip()
        if not canonical or not formula:
            raise PubChemError("PubChem returned an incomplete candidate record.")
        weight: float | None
        try:
            weight = float(record["MolecularWeight"])
        except (KeyError, TypeError, ValueError):
            weight = None
        return cls(
            cid=cid,
            name=str(record.get("IUPACName") or f"PubChem CID {cid}"),
            canonical_smiles=canonical,
            isomeric_smiles=isomeric,
            molecular_weight=weight,
            molecular_formula=formula,
        )


class PubChemClient:
    """Small defensive PUG REST client with retries, timeouts, and response checks."""

    def __init__(
        self,
        timeout: float = 10.0,
        retries: int = 2,
        backoff_seconds: float = 0.7,
        session: requests.Session | None = None,
    ) -> None:
        self.timeout = timeout
        self.retries = retries
        self.backoff_seconds = backoff_seconds
        self.session = session or requests.Session()

    def search_formula(self, formula: str, limit: int = 30) -> list[PubChemCompound]:
        """Return candidate structures for an exact formula search."""

        safe_limit = max(1, min(int(limit), 50))
        encoded_formula = quote(formula, safe="")
        url = f"{PUBCHEM_BASE}/compound/fastformula/{encoded_formula}/cids/JSON?MaxRecords={safe_limit}"
        payload = self._get_json(url)

        fallback_records = payload.get("PropertyTable", {}).get("Properties")
        if isinstance(fallback_records, list) and any(
            isinstance(record, dict) and (record.get("CanonicalSMILES") or record.get("ConnectivitySMILES") or record.get("SMILES")) for record in fallback_records
        ):
            return self._parse_property_records(fallback_records, safe_limit)

        if isinstance(fallback_records, list):
            cids = [record.get("CID") for record in fallback_records if isinstance(record, dict)]
        else:
            cids = payload.get("IdentifierList", {}).get("CID")
        if cids is None:
            raise PubChemError("PubChem response did not contain candidate CIDs.")
        if not isinstance(cids, list):
            raise PubChemError("PubChem returned an unexpected CID-list schema.")
        clean_cids = [int(cid) for cid in cids[:safe_limit] if cid is not None]
        if not clean_cids:
            return []

        property_url = (
            f"{PUBCHEM_BASE}/compound/cid/{','.join(str(cid) for cid in clean_cids)}/property/"
            f"{PROPERTY_FIELDS}/JSON"
        )
        property_payload = self._get_json(property_url)
        records = property_payload.get("PropertyTable", {}).get("Properties")
        return self._parse_property_records(records, safe_limit)

    def _parse_property_records(self, records: object, safe_limit: int) -> list[PubChemCompound]:
        """Validate and convert PubChem property records."""

        if records is None:
            raise PubChemError("PubChem response did not contain a property table.")
        if not isinstance(records, list):
            raise PubChemError("PubChem returned an unexpected property-table schema.")

        candidates: list[PubChemCompound] = []
        for record in records[:safe_limit]:
            if not isinstance(record, dict):
                continue
            try:
                candidates.append(PubChemCompound.from_record(record))
            except PubChemError as exc:
                LOGGER.warning("Skipping malformed PubChem record: %s", exc)
        return candidates

    def _get_json(self, url: str) -> dict[str, Any]:
        last_error: Exception | None = None
        for attempt in range(self.retries + 1):
            try:
                response = self.session.get(url, timeout=self.timeout)
                if response.status_code == 404:
                    return {"PropertyTable": {"Properties": []}}
                if response.status_code in {429, 500, 502, 503, 504} and attempt < self.retries:
                    time.sleep(self.backoff_seconds * (attempt + 1))
                    continue
                response.raise_for_status()
                data = response.json()
                if not isinstance(data, dict):
                    raise PubChemError("PubChem returned a non-object JSON payload.")
                return data
            except requests.Timeout as exc:
                last_error = exc
                if attempt < self.retries:
                    time.sleep(self.backoff_seconds * (attempt + 1))
                    continue
            except requests.RequestException as exc:
                last_error = exc
                if attempt < self.retries:
                    time.sleep(self.backoff_seconds * (attempt + 1))
                    continue
            except ValueError as exc:
                raise PubChemError("PubChem returned invalid JSON.") from exc
        raise PubChemError(f"PubChem request failed: {last_error}")

