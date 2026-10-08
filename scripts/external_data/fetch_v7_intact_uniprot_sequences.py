#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path


def fetch_text(url: str, timeout: int = 60, retries: int = 3) -> str:
    err: Exception | None = None
    for i in range(retries):
        try:
            req = urllib.request.Request(
                url,
                headers={"User-Agent": "cigat-esm2-research/1.0"},
            )
            with urllib.request.urlopen(req, timeout=timeout) as response:
                return response.read().decode("utf-8")
        except Exception as exc:  # pragma: no cover - network path
            err = exc
            time.sleep(1.5 * (i + 1))
    raise RuntimeError(f"failed URL after {retries} attempts: {url}: {err}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cases", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--chunk-size", type=int, default=70)
    args = parser.parse_args()

    data = json.loads(Path(args.cases).read_text())
    identifiers: set[str] = set()
    for case in data["examples"]:
        for identifier in [
            case["protein"],
            *case["increase_partners"],
            *case["decrease_partners"],
        ]:
            if identifier.startswith("uniprotkb:"):
                identifiers.add(identifier.split(":", 1)[1])

    isoforms = sorted(x for x in identifiers if "-" in x)
    canonical = sorted(identifiers - set(isoforms))
    sequences: dict[str, str] = {}
    metadata: dict[str, dict[str, str]] = {}

    for start in range(0, len(canonical), args.chunk_size):
        chunk = canonical[start : start + args.chunk_size]
        query = " OR ".join(f"accession:{accession}" for accession in chunk)
        params = urllib.parse.urlencode(
            {
                "query": query,
                "format": "tsv",
                "fields": (
                    "accession,sequence,reviewed,protein_name,"
                    "gene_names,organism_id"
                ),
            }
        )
        text = fetch_text("https://rest.uniprot.org/uniprotkb/stream?" + params)
        reader = csv.DictReader(text.splitlines(), delimiter="\t")
        for row in reader:
            accession = (row.get("Entry") or "").strip()
            sequence = (row.get("Sequence") or "").strip().upper()
            if accession and sequence:
                sequences[accession] = sequence
                metadata[accession] = {
                    key: (value or "").strip()
                    for key, value in row.items()
                    if key != "Sequence"
                }
        time.sleep(0.15)

    for accession in isoforms:
        try:
            text = fetch_text(
                f"https://rest.uniprot.org/uniprotkb/"
                f"{urllib.parse.quote(accession)}.fasta",
                timeout=30,
                retries=2,
            )
            lines = [line.strip() for line in text.splitlines() if line.strip()]
            if lines and lines[0].startswith(">"):
                sequence = "".join(lines[1:]).upper()
                if sequence:
                    sequences[accession] = sequence
                    metadata[accession] = {
                        "Entry": accession,
                        "FASTA_header": lines[0][1:],
                    }
        except Exception as exc:  # pragma: no cover - network path
            metadata[accession] = {
                "Entry": accession,
                "error": str(exc),
            }
        time.sleep(0.15)

    missing = sorted(identifiers - set(sequences))
    output = {
        "schema_version": 1,
        "source": "UniProt REST API",
        "requested_ids": len(identifiers),
        "resolved_ids": len(sequences),
        "missing_ids": missing,
        "sequences": sequences,
        "metadata": metadata,
    }
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(output, indent=2, sort_keys=True) + "\n")
    print(
        json.dumps(
            {
                "requested_ids": len(identifiers),
                "resolved_ids": len(sequences),
                "missing_ids": missing,
                "isoforms_requested": len(isoforms),
            },
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
