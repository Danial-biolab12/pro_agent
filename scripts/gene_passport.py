#!/usr/bin/env python3
"""Automate HGNC/NCBI normalisation and build a "passport" for a gene/protein.

The script implements Step A0/A1 of the curation workflow:

* Normalise an input gene/protein symbol against HGNC to obtain stable IDs and
  aliases.
* Fetch the companion NCBI Gene record to populate a lightweight "passport"
  summary (official name, description, genomic locus, resource links, etc.).

Example usage::

    python3 scripts/gene_passport.py NRF2

The output is printed as JSON and contains two sections:

```
{
  "gene_protein": {
    "symbol": "NRF2",
    "hgnc_id": "HGNC:7782",
    "ncbi_gene_id": "4780",
    "species": "Homo sapiens",
    "aliases": ["NFE2L2", ...]
  },
  "passport": {
    "name": "nuclear factor, erythroid 2 like 2",
    ...
  }
}
```

Missing fields are emitted as ``null`` or empty lists so that downstream steps
can decide how to handle incomplete metadata. The script performs only
client-side validation; API errors or missing records are surfaced as
exceptions with descriptive messages so that operators can correct the input
symbol.
"""

from __future__ import annotations

import argparse
import json
import sys
from dataclasses import dataclass, asdict, field
from typing import Dict, Iterable, List, Optional

import requests

HGNC_BASE_URL = "https://rest.genenames.org"
HGNC_HEADERS = {"Accept": "application/json"}
NCBI_EUTILS_SUMMARY_URL = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
)


class GenePassportError(RuntimeError):
    """Custom error type for signalling lookup failures."""


@dataclass
class GeneProtein:
    symbol: str
    hgnc_id: Optional[str]
    ncbi_gene_id: Optional[str]
    species: str = "Homo sapiens"
    aliases: List[str] = field(default_factory=list)


@dataclass
class GenePassport:
    gene_protein: GeneProtein
    name: Optional[str]
    description: Optional[str]
    location: Optional[str]
    gene_type: Optional[str]
    uniprot_ids: List[str]
    ensembl_gene_id: Optional[str]
    other_designations: List[str]
    resources: Dict[str, str]

    @classmethod
    def from_sources(
        cls, symbol: str, hgnc_record: Dict[str, object], ncbi_summary: Dict[str, object]
    ) -> "GenePassport":
        aliases = collect_aliases(hgnc_record)
        entrez_id = get_optional_str(hgnc_record, "entrez_id")

        gene_protein = GeneProtein(
            symbol=symbol,
            hgnc_id=get_optional_str(hgnc_record, "hgnc_id"),
            ncbi_gene_id=entrez_id,
            species="Homo sapiens",
            aliases=aliases,
        )

        resources = {
            "HGNC": build_hgnc_url(gene_protein.hgnc_id),
        }
        if gene_protein.ncbi_gene_id:
            resources["NCBI Gene"] = build_ncbi_gene_url(gene_protein.ncbi_gene_id)
        for accession in get_list(hgnc_record.get("uniprot_ids")):
            resources.setdefault("UniProt", build_uniprot_url(accession))

        summary_data = ncbi_summary.get("result", {}) if ncbi_summary else {}
        summary = summary_data.get(gene_protein.ncbi_gene_id or "")

        return cls(
            gene_protein=gene_protein,
            name=get_optional_str(hgnc_record, "name")
            or (summary or {}).get("nomenclatures", {}).get("name"),
            description=(summary or {}).get("description"),
            location=get_optional_str(hgnc_record, "location")
            or (summary or {}).get("maplocation"),
            gene_type=get_optional_str(hgnc_record, "locus_type"),
            uniprot_ids=get_list(hgnc_record.get("uniprot_ids")),
            ensembl_gene_id=get_optional_str(hgnc_record, "ensembl_gene_id"),
            other_designations=get_list((summary or {}).get("otherdesignations")),
            resources={k: v for k, v in resources.items() if v},
        )

    def to_dict(self) -> Dict[str, object]:
        result = asdict(self)
        result["gene_protein"] = asdict(self.gene_protein)
        return result


def get_optional_str(record: Dict[str, object], key: str) -> Optional[str]:
    value = record.get(key)
    if isinstance(value, str) and value.strip():
        return value
    return None


def get_list(value: object) -> List[str]:
    if not value:
        return []
    if isinstance(value, str):
        return [value]
    if isinstance(value, Iterable):
        return [str(item) for item in value if str(item).strip()]
    return []


def collect_aliases(hgnc_record: Dict[str, object]) -> List[str]:
    aliases = set()
    for key in ("alias_symbol", "alias_name", "prev_symbol", "prev_name"):
        aliases.update(get_list(hgnc_record.get(key)))
    aliases.discard(hgnc_record.get("symbol"))
    return sorted(aliases)


def build_hgnc_url(hgnc_id: Optional[str]) -> Optional[str]:
    if not hgnc_id:
        return None
    return f"https://www.genenames.org/data/gene-symbol-report/#!/hgnc_id/{hgnc_id.split(':')[-1]}"


def build_ncbi_gene_url(entrez_id: str) -> str:
    return f"https://www.ncbi.nlm.nih.gov/gene/{entrez_id}"


def build_uniprot_url(accession: str) -> str:
    return f"https://www.uniprot.org/uniprotkb/{accession}/entry"


def fetch_hgnc_record(symbol: str) -> Dict[str, object]:
    url = f"{HGNC_BASE_URL}/fetch/symbol/{symbol}"
    response = requests.get(url, headers=HGNC_HEADERS, timeout=20)
    if response.status_code == 404:
        raise GenePassportError(f"No HGNC record found for symbol '{symbol}'.")
    if response.status_code != 200:
        raise GenePassportError(
            f"HGNC lookup failed for '{symbol}' (status {response.status_code})."
        )
    payload = response.json()
    docs = payload.get("response", {}).get("docs", [])
    if not docs:
        raise GenePassportError(f"HGNC did not return any records for '{symbol}'.")
    return docs[0]


def fetch_ncbi_summary(
    entrez_id: Optional[str], *, email: Optional[str] = None, api_key: Optional[str] = None
) -> Dict[str, object]:
    if not entrez_id:
        return {}
    params = {"db": "gene", "id": entrez_id, "retmode": "json"}
    if email:
        params["email"] = email
    if api_key:
        params["api_key"] = api_key
    response = requests.get(NCBI_EUTILS_SUMMARY_URL, params=params, timeout=20)
    if response.status_code != 200:
        raise GenePassportError(
            "NCBI Gene summary request failed "
            f"(status {response.status_code}) for Gene ID {entrez_id}."
        )
    return response.json()


def generate_passport(
    symbol: str, *, email: Optional[str] = None, api_key: Optional[str] = None
) -> GenePassport:
    hgnc_record = fetch_hgnc_record(symbol)
    entrez_id = get_optional_str(hgnc_record, "entrez_id")
    ncbi_summary = (
        fetch_ncbi_summary(entrez_id, email=email, api_key=api_key) if entrez_id else {}
    )
    return GenePassport.from_sources(symbol, hgnc_record, ncbi_summary)


def parse_args(argv: Optional[Iterable[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "symbol",
        nargs="?",
        help="Gene/protein symbol to normalise (e.g. NRF2, APOE).",
    )
    parser.add_argument(
        "--indent",
        type=int,
        default=None,
        help="Pretty-print JSON with the provided indentation level.",
    )
    parser.add_argument(
        "--email",
        help="Contact e-mail transmitted to NCBI E-utilities (recommended by NCBI).",
    )
    parser.add_argument(
        "--ncbi-api-key",
        help="NCBI API key to increase request throughput (optional).",
    )
    return parser.parse_args(argv)


def main(argv: Optional[Iterable[str]] = None) -> int:
    args = parse_args(argv)
    symbol = args.symbol
    if not symbol:
        try:
            symbol = input("Enter gene/protein symbol: ").strip()
        except EOFError:
            symbol = ""
    if not symbol:
        print("error: a gene/protein symbol is required", file=sys.stderr)
        return 1
    try:
        passport = generate_passport(
            symbol,
            email=args.email,
            api_key=args.ncbi_api_key,
        )
    except (GenePassportError, requests.RequestException) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1

    json_kwargs = {"ensure_ascii": False}
    if args.indent is not None:
        json_kwargs["indent"] = args.indent
    print(json.dumps(passport.to_dict(), **json_kwargs))
    return 0


if __name__ == "__main__":
    sys.exit(main())
