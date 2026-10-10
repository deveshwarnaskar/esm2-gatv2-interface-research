#!/usr/bin/env python3
from __future__ import annotations

import hashlib
import itertools
import json
import sys
import urllib.request
from pathlib import Path

EXPECTED = "424a0d69d9cc11af20ab70bcdb7d7f5bef94a742fead18173eee58f43f980a30"
TARGETS = [
    ("Aim21", "P40563"),
    ("Arc18", "Q05933"),
    ("Bbc1", "P47068"),
    ("Bzz1", "P38822"),
    ("Lsb3", "P43603"),
    ("Osh2", "Q12451"),
    ("Pan1", "P32521"),
    ("Srv2", "P17555"),
]
AA = set("ACDEFGHIKLMNPQRSTVWY")


def sha(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def fetch_fasta(accession: str) -> str:
    url = f"https://rest.uniprot.org/uniprotkb/{accession}.fasta"
    req = urllib.request.Request(url, headers={"User-Agent": "V49-reproducibility-probe/1.0"})
    with urllib.request.urlopen(req, timeout=60) as r:
        text = r.read().decode("utf-8")
    seq = "".join(line.strip() for line in text.splitlines() if not line.startswith(">"))
    if not seq or any(a not in AA for a in seq):
        raise RuntimeError(f"bad canonical sequence for {accession}")
    return seq


def serialize(rows, columns, newline: str, final_newline: bool, gene_case: str, index_mode: str) -> bytes:
    def gene_value(g):
        return g.upper() if gene_case == "upper" else g

    header = list(columns)
    if index_mode == "blank":
        header = [""] + header
    elif index_mode == "index":
        header = ["index"] + header
    lines = ["\t".join(header)]
    for idx, (gene, accession, sequence) in enumerate(rows):
        values = {
            "gene": gene_value(gene),
            "accession": accession,
            "sequence": sequence,
            "length": str(len(sequence)),
            "uniprot": accession,
        }
        row = [values[c] for c in columns]
        if index_mode in ("blank", "index"):
            row = [str(idx)] + row
        lines.append("\t".join(row))
    text = newline.join(lines)
    if final_newline:
        text += newline
    return text.encode("utf-8")


def main() -> None:
    out_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("targets/uniprot.tsv")
    base_rows = [(gene, acc, fetch_fasta(acc)) for gene, acc in TARGETS]
    metadata = {gene: {"accession": acc, "length": len(seq), "sequence_sha256": sha(seq.encode())}
                for gene, acc, seq in base_rows}
    print("CURRENT_UNIPROT", json.dumps(metadata, sort_keys=True))

    schemas = [
        ("gene", "sequence"),
        ("gene", "accession", "sequence"),
        ("gene", "sequence", "accession"),
        ("accession", "gene", "sequence"),
        ("gene", "uniprot", "sequence"),
        ("gene", "sequence", "uniprot"),
        ("gene", "sequence", "length"),
        ("gene", "accession", "sequence", "length"),
        ("accession", "gene", "sequence", "length"),
        ("gene", "accession", "length", "sequence"),
    ]

    count = 0
    for rows in itertools.permutations(base_rows):
        for columns in schemas:
            for gene_case in ("mixed", "upper"):
                for index_mode in ("none", "blank", "index"):
                    for newline in ("\n", "\r\n"):
                        for final_newline in (True, False):
                            b = serialize(rows, columns, newline, final_newline, gene_case, index_mode)
                            count += 1
                            if sha(b) == EXPECTED:
                                out_path.parent.mkdir(parents=True, exist_ok=True)
                                out_path.write_bytes(b)
                                print("MATCH", json.dumps({
                                    "sha256": EXPECTED,
                                    "row_order": [r[0] for r in rows],
                                    "columns": columns,
                                    "gene_case": gene_case,
                                    "index_mode": index_mode,
                                    "newline": "CRLF" if newline == "\r\n" else "LF",
                                    "final_newline": final_newline,
                                    "tried": count,
                                    "path": str(out_path),
                                }, sort_keys=True))
                                return
    print(f"NO_MATCH tried={count} expected={EXPECTED}")
    raise SystemExit(2)


if __name__ == "__main__":
    main()
