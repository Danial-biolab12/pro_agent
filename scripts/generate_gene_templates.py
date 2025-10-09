#!/usr/bin/env python3
"""Generate template outputs for gene annotation workflow.

This script reads a JSON file containing curated gene/protein metadata and
produces the scaffold files described in the project SOP:
- /json/<GENE>.json master card
- /csv/<GENE>_annotations.csv annotation table
- /wiki/<GENE>.md wiki summary stub
- ensures /evidence/ directory exists for downstream figure capture

Only the information present in the input JSON is populated. All missing fields
are left as empty strings so that curators can fill them manually. The script
adds a timestamp and normalises annotation structures to keep the format
consistent across different gene records.
"""

from __future__ import annotations

import argparse
import csv
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, MutableMapping, Optional

OUTPUT_DIRS = {
    "json": "json",
    "csv": "csv",
    "wiki": "wiki",
    "evidence": "evidence",
}


def load_gene_record(path: Path) -> Dict[str, Any]:
    with path.open("r", encoding="utf-8") as handle:
        data = json.load(handle)
    if not isinstance(data, Mapping):  # pragma: no cover - guard rail
        raise TypeError("Input JSON must contain an object at the top level")
    return dict(data)


def default_annotation_row(symbol: str, uniprot_id: str) -> Dict[str, Any]:
    return {
        "seq_type": "AA",
        "interval": {"start": 0, "end": 0},
        "modification": "",
        "function_effect": "",
        "longevity_association": "NA",
        "evidence": [
            {"pmid": "", "pmcid": "", "figure": "", "quote": ""}
        ],
        "confidence": "low",
    }


def build_master_template(record: Mapping[str, Any]) -> Dict[str, Any]:
    protein_fields = {
        "symbol": record.get("symbol", ""),
        "uniprot_id": record.get("uniprot_id", ""),
        "hgnc_id": record.get("hgnc_id", ""),
        "ncbi_gene_id": record.get("ncbi_gene_id", ""),
        "ensembl_id": record.get("ensembl_id", ""),
        "species": record.get("species", "Homo sapiens"),
        "protein_sequence_ref": record.get("protein_sequence_ref", ""),
        "function_text": record.get("function_text", ""),
        "longevity_summary": record.get("longevity_summary", ""),
    }

    structure = {
        "alphafold_url": record.get("alphafold_url", ""),
        "domains": record.get("domains", []),
        "motifs": record.get("motifs", []),
    }

    annotations = record.get("annotations") or []
    if not annotations:
        annotations = [default_annotation_row(protein_fields["symbol"], protein_fields["uniprot_id"])]

    master = {
        "protein": protein_fields,
        "structure": structure,
        "annotations": annotations,
        "small_molecules": record.get("small_molecules", []),
        "aging_links": record.get("aging_links", []),
        "longevitymap": record.get("longevitymap", []),
        "provenance": {
            "search_queries": record.get("search_queries", []),
            "timestamp_utc": datetime.now(timezone.utc)
            .replace(microsecond=0)
            .isoformat()
            .replace("+00:00", "Z"),
        },
    }
    return master


def write_json_output(base_dir: Path, symbol: str, master: Mapping[str, Any]) -> Path:
    json_dir = base_dir / OUTPUT_DIRS["json"]
    json_dir.mkdir(parents=True, exist_ok=True)
    path = json_dir / f"{symbol}.json"
    with path.open("w", encoding="utf-8") as handle:
        json.dump(master, handle, ensure_ascii=False, indent=2)
        handle.write("\n")
    return path


def flatten_annotation_for_csv(symbol: str, uniprot: str, annotation: Mapping[str, Any]) -> List[str]:
    interval = annotation.get("interval") or {}
    evidence_items = annotation.get("evidence") or []
    refs: List[str] = []
    for item in evidence_items:
        parts = []
        pmid = item.get("pmid")
        pmcid = item.get("pmcid")
        if pmid:
            parts.append(f"PMID:{pmid}")
        if pmcid:
            parts.append(f"PMCID:{pmcid}")
        figure = item.get("figure")
        if figure:
            parts.append(figure)
        quote = item.get("quote")
        if quote:
            parts.append(quote)
        if parts:
            refs.append(" | ".join(parts))
    refs_str = "; ".join(refs)
    return [
        symbol,
        uniprot,
        annotation.get("seq_type", ""),
        str(interval.get("start", "")),
        str(interval.get("end", "")),
        annotation.get("modification", ""),
        annotation.get("function_effect", ""),
        annotation.get("longevity_association", ""),
        refs_str,
        annotation.get("confidence", ""),
    ]


def write_csv_output(base_dir: Path, symbol: str, uniprot: str, annotations: Iterable[Mapping[str, Any]]) -> Path:
    csv_dir = base_dir / OUTPUT_DIRS["csv"]
    csv_dir.mkdir(parents=True, exist_ok=True)
    path = csv_dir / f"{symbol}_annotations.csv"
    header = [
        "gene",
        "uniprot",
        "seq_type",
        "start",
        "end",
        "modification",
        "function_effect",
        "longevity_assoc",
        "refs",
        "confidence",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(header)
        for annotation in annotations:
            writer.writerow(flatten_annotation_for_csv(symbol, uniprot, annotation))
    return path


def format_annotation_table_rows(annotations: Iterable[Mapping[str, Any]]) -> List[str]:
    rows: List[str] = []
    for annotation in annotations:
        interval = annotation.get("interval") or {}
        start = interval.get("start", "–")
        end = interval.get("end", "–")
        if start == "" and end == "":
            interval_str = "–"
        else:
            interval_str = f"{start}–{end}"
        rows.append(
            "| {interval} | {mod} | {effect} | {longevity} | {refs} |".format(
                interval=interval_str,
                mod=annotation.get("modification", "–") or "–",
                effect=annotation.get("function_effect", "–") or "–",
                longevity=annotation.get("longevity_association", "NA") or "NA",
                refs="; ".join(
                    filter(
                        None,
                        [
                            "PMID:" + ev.get("pmid", "")
                            if ev.get("pmid")
                            else ""
                            for ev in annotation.get("evidence", [])
                        ],
                    )
                )
                or "–",
            )
        )
    if not rows:
        rows.append("| – | – | – | – | – |")
    return rows


def write_markdown_output(base_dir: Path, master: Mapping[str, Any]) -> Path:
    wiki_dir = base_dir / OUTPUT_DIRS["wiki"]
    wiki_dir.mkdir(parents=True, exist_ok=True)

    protein = master.get("protein", {})
    symbol = protein.get("symbol", "UNKNOWN")
    uniprot = protein.get("uniprot_id", "TBD") or "TBD"
    function_text = protein.get("function_text", "") or "TBD"

    structure = master.get("structure", {})
    alphafold_url = structure.get("alphafold_url", "") or "TBD"

    domains = structure.get("domains", []) or []
    motifs = structure.get("motifs", []) or []

    annotations = master.get("annotations", []) or []

    path = wiki_dir / f"{symbol}.md"

    lines: List[str] = [
        f"# {symbol} ({uniprot})",
        "",
        f"**Function.** {function_text}",
        "**Conservation & Orthologs.** TBD",
        "**Domains/Motifs.** "
        + (", ".join(d.get("name", "") for d in domains) if domains else "TBD"),
        f"**Structure.** AlphaFold: {alphafold_url}",
        "",
        "## Sequence → Function (Longevity)",
        "| Interval | Modification | Effect | Longevity | Evidence |",
        "|---|---|---|---|---|",
    ]
    lines.extend(format_annotation_table_rows(annotations))
    lines.extend(
        [
            "",
            "## Small molecules",
        ]
    )

    small_molecules = master.get("small_molecules", []) or []
    if small_molecules:
        for item in small_molecules:
            compound = item.get("compound", "Unknown compound")
            mechanism = item.get("effect", "effect TBD")
            site = item.get("site", item.get("site/region", "region TBD"))
            refs = item.get("refs", [])
            ref_str = ", ".join(refs) if refs else "refs TBD"
            lines.append(f"- {compound} — {site} → {mechanism} ({ref_str})")
    else:
        lines.append("- TBD")

    lines.extend(["", "## References", "- TBD"])

    with path.open("w", encoding="utf-8") as handle:
        handle.write("\n".join(lines) + "\n")
    return path


def ensure_evidence_dir(base_dir: Path) -> Path:
    evidence_dir = base_dir / OUTPUT_DIRS["evidence"]
    evidence_dir.mkdir(parents=True, exist_ok=True)
    return evidence_dir


def generate_outputs(input_path: Path, output_root: Path) -> Dict[str, Path]:
    record = load_gene_record(input_path)
    master = build_master_template(record)

    symbol = master.get("protein", {}).get("symbol", "unknown") or "unknown"
    uniprot = master.get("protein", {}).get("uniprot_id", "") or ""

    ensure_evidence_dir(output_root)
    outputs = {
        "json": write_json_output(output_root, symbol, master),
        "csv": write_csv_output(output_root, symbol, uniprot, master["annotations"]),
        "wiki": write_markdown_output(output_root, master),
    }
    return outputs


def parse_args(argv: Optional[Iterable[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "input",
        type=Path,
        help="Path to the curated gene JSON file (e.g. data/NRF2.json)",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("output"),
        help="Directory where the templated outputs will be written.",
    )
    return parser.parse_args(argv)


def main(argv: Optional[Iterable[str]] = None) -> None:
    args = parse_args(argv)
    outputs = generate_outputs(args.input, args.output_dir)
    for kind, path in outputs.items():
        print(f"[{kind}] {path}")


if __name__ == "__main__":
    main()
