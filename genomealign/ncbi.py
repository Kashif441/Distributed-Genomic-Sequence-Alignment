"""Minimal NCBI E-utilities client (esearch + efetch GenBank XML).

Follows NCBI usage guidance: identifies the tool, sends an e-mail address
only if NCBI_EMAIL is set, uses NCBI_API_KEY if provided, stays below the
request-rate limit (3/s without a key, 10/s with one) and retries transient
failures with exponential backoff.
"""

from __future__ import annotations

import os
import time
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field
from datetime import date

import requests

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
TOOL = "GenomeAlignStudio"


class NCBIError(RuntimeError):
    pass


@dataclass
class GenBankRecord:
    accession: str            # accession.version
    organism: str
    definition: str
    taxonomy: str
    molecule: str
    length: int
    sequence: str             # raw (lowercase) sequence from NCBI
    gene: str = ""
    product: str = ""
    retrieved: str = field(default_factory=lambda: date.today().isoformat())

    @property
    def source_url(self) -> str:
        return f"https://www.ncbi.nlm.nih.gov/nuccore/{self.accession}"


class EntrezClient:
    def __init__(self, timeout: float = 30.0, retries: int = 4):
        self.session = requests.Session()
        self.session.headers["User-Agent"] = f"{TOOL}/1.0 (python-requests)"
        self.timeout = timeout
        self.retries = retries
        self.api_key = os.environ.get("NCBI_API_KEY", "").strip()
        self.email = os.environ.get("NCBI_EMAIL", "").strip()
        self.min_interval = 0.11 if self.api_key else 0.36
        self._last_request = 0.0

    def _params(self, params: dict) -> dict:
        params = dict(params, tool=TOOL)
        if self.api_key:
            params["api_key"] = self.api_key
        if self.email:
            params["email"] = self.email
        return params

    def _get(self, endpoint: str, params: dict) -> requests.Response:
        last_error = None
        for attempt in range(self.retries):
            wait = self.min_interval - (time.monotonic() - self._last_request)
            if wait > 0:
                time.sleep(wait)
            self._last_request = time.monotonic()
            try:
                response = self.session.get(EUTILS + endpoint, params=self._params(params),
                                            timeout=self.timeout)
                if response.status_code == 429 or response.status_code >= 500:
                    raise NCBIError(f"HTTP {response.status_code} from NCBI")
                response.raise_for_status()
                return response
            except (requests.RequestException, NCBIError) as error:
                last_error = error
                time.sleep(min(8.0, 1.0 * 2 ** attempt))
        raise NCBIError(f"NCBI request failed after {self.retries} attempts: {last_error}")

    def search(self, term: str, retmax: int = 5) -> list[str]:
        response = self._get("esearch.fcgi", {"db": "nuccore", "term": term,
                                              "retmax": retmax, "retmode": "json"})
        try:
            return response.json()["esearchresult"].get("idlist", [])
        except (ValueError, KeyError) as error:
            raise NCBIError(f"Unexpected esearch response: {error}") from error

    def fetch(self, identifiers: list[str]) -> list[GenBankRecord]:
        """Fetches GenBank XML for UIDs or accession.version identifiers."""
        if not identifiers:
            return []
        response = self._get("efetch.fcgi", {"db": "nuccore", "id": ",".join(identifiers),
                                             "rettype": "gb", "retmode": "xml"})
        return parse_gbseq_xml(response.content)


def _text(element, path: str) -> str:
    found = element.find(path)
    return (found.text or "").strip() if found is not None and found.text else ""


def parse_gbseq_xml(content: bytes) -> list[GenBankRecord]:
    try:
        root = ET.fromstring(content)
    except ET.ParseError as error:
        raise NCBIError(f"Could not parse NCBI GenBank XML: {error}") from error
    if root.tag != "GBSet":
        message = root.findtext(".//ERROR") or root.tag
        raise NCBIError(f"NCBI returned no GenBank records ({message}).")
    records = []
    for seq in root.findall("GBSeq"):
        gene, product = "", ""
        for feature in seq.findall("GBSeq_feature-table/GBFeature"):
            key = _text(feature, "GBFeature_key")
            if key not in ("gene", "CDS", "rRNA", "mRNA"):
                continue
            for qualifier in feature.findall("GBFeature_quals/GBQualifier"):
                name = _text(qualifier, "GBQualifier_name")
                value = _text(qualifier, "GBQualifier_value")
                if name == "gene" and not gene:
                    gene = value
                elif name == "product" and not product:
                    product = value
        sequence = _text(seq, "GBSeq_sequence")
        records.append(GenBankRecord(
            accession=_text(seq, "GBSeq_accession-version"),
            organism=_text(seq, "GBSeq_organism"),
            definition=_text(seq, "GBSeq_definition"),
            taxonomy=_text(seq, "GBSeq_taxonomy"),
            molecule=_text(seq, "GBSeq_moltype"),
            length=int(_text(seq, "GBSeq_length") or len(sequence)),
            sequence=sequence,
            gene=gene,
            product=product,
        ))
    return records
