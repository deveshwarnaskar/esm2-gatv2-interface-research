#!/usr/bin/env python3
from __future__ import annotations

import csv
import hashlib
import io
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


def candidate_bytes(rows, header, fields, newline: str, final_newline: bool) -> bytes:
    out = io.StringIO(newline="")
    w = csv.writer(out, delimiter="\t", lineterminator=newline)
    w.writerow(header)
    for gene, accession, sequence in rows:
        mapping = {"gene": gene, "accession": accession, "sequence": sequence}
        w.writerow([mapping[f] for f in fields])
    s = out.getvalue()
    if not final_newline:
        s = s[:-len(newline)] if s.endswith(newline) else s
    return s.encode("utf-8")


def main() -> None:
    out_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("targets/uniprot.tsv")
    rows = [(gene, acc, fetch_fasta(acc)) for gene, acc in TARGETS]
    print(json.dumps({gene: {"accession": acc, "length": len(seq)} for gene, acc, seq in rows}, sort_keys=True))

    # The frozen loader requires literal columns `gene` and `sequence`, but tolerates
    # additional columns. Try the small, explicit family of natural TSV serializations
    # used by the research scripts; never accept anything unless the frozen SHA matches.
    schemas = [
        (("gene", "sequence"), ("gene", "sequence")),
        (("gene", "accession", "sequence"), ("gene", "accession", "sequence")),
        (("gene", "sequence", "accession"), ("gene", "sequence", "accession")),
        (("accession", "gene", "sequence"), ("accession", "gene", "sequence")),
    ]
    orders = [rows]
    # Also test case-normalized gene labels; loader uppercases them.
    gene_variants = [
        rows,
        [(g.upper(), a, s) for g, a, s in rows],
    ]

    tried = []
    for rr in gene_variants:
        for header, fields in schemas:
            for newline in ("\n", "\r\n"):
                for final_newline in (True, False):
                    b = candidate_bytes(rr, header, fields, newline, final_newline)
                    h = sha(b)
                    tried.append((h, header, newline == "\r\n", final_newline))
                    if h == EXPECTED:
                        out_path.parent.mkdir(parents=True, exist_ok=True)
                        out_path.write_bytes(b)
                        print(f"MATCH {EXPECTED} -> {out_path}")
                        return

    print("No exact frozen-byte match from the natural schemas.")
    for h, header, crlf, final in tried:
        print(h, header, "CRLF" if crlf else "LF", "final-newline" if final else "no-final-newline")
    raise SystemExit(2)


if __name__ == "__main__":
    main()
