"""Build a score-blind Dockground Set 2 pilot queue from a frozen HTML snapshot.

The Dockground site advertises Set 2 as 100 poses for 396 benchmark complexes,
but the current per-complex HTML table need not expose all archive members.  We
therefore record both the advertised cardinality and the observed table count
instead of silently treating a website-table discrepancy as a data error.

This script does not inspect model scores or docking quality fields when choosing
complexes.  It filters only to single-chain/single-chain unbound partners and
then hash-ranks PDB identifiers.  Coordinate and pose QC happens later, before a
paired-pose manifest is frozen.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from html.parser import HTMLParser
from pathlib import Path

SOURCE_URL = "https://dockground.compbio.ku.edu/unbound/decoy/decoy-set2.php"
ARCHIVE_URL = (
    "https://dockground.compbio.ku.edu/downloads/unbound/decoy/"
    "decoys-set2-1.0.tgz"
)
ADVERTISED_COMPLEX_COUNT = 396
PILOT_SEED = "cigat-counterfactual-dockground-set2-pilot-v0"
FIELDS = (
    "download_label", "near_native_rank", "ligand_ca_rmsd", "interface_ca_rmsd",
    "bound_pdb", "bound_chains", "unbound1_pdb", "unbound1_chains",
    "unbound1_bound_rmsd", "unbound2_pdb", "unbound2_chains",
    "unbound2_bound_rmsd",
)


class _TableParser(HTMLParser):
    def __init__(self):
        super().__init__()
        self.rows: list[list[str]] = []
        self._row: list[str] | None = None
        self._cell: list[str] | None = None

    def handle_starttag(self, tag, attrs):
        tag = tag.lower()
        if tag == "tr":
            self._row = []
        elif tag in {"td", "th"} and self._row is not None:
            self._cell = []

    def handle_data(self, data):
        if self._cell is not None:
            self._cell.append(data)

    def handle_endtag(self, tag):
        tag = tag.lower()
        if tag in {"td", "th"} and self._cell is not None and self._row is not None:
            self._row.append(" ".join("".join(self._cell).split()))
            self._cell = None
        elif tag == "tr" and self._row is not None:
            self.rows.append(self._row)
            self._row = None


def parse_rows(html_bytes: bytes) -> list[dict[str, str]]:
    """Extract only complete Set-2 data rows; never infer absent table entries."""
    parser = _TableParser()
    parser.feed(html_bytes.decode("utf-8", "replace"))
    records: list[dict[str, str]] = []
    for row in parser.rows:
        if len(row) != len(FIELDS) or row[0].strip().lower() != "decoys":
            continue
        record = dict(zip(FIELDS, row))
        pdb = record["bound_pdb"].strip().lower()
        if len(pdb) != 4 or not pdb.isalnum():
            raise ValueError(f"unexpected bound PDB identifier: {record['bound_pdb']!r}")
        record["bound_pdb"] = pdb
        records.append(record)
    if not records:
        raise ValueError("no complete Dockground Set 2 rows found")
    pdbs = [r["bound_pdb"] for r in records]
    if len(set(pdbs)) != len(pdbs):
        raise ValueError("duplicate bound PDB identifiers in source table")
    return records


def _unbound_chain_ids(mapping: str) -> str:
    if ":" not in mapping:
        raise ValueError(f"unexpected Dockground chain mapping: {mapping!r}")
    return mapping.split(":", 1)[0].strip()


def single_chain_pair(record: dict[str, str]) -> bool:
    """Require one PDB-style chain in each unbound docking partner."""
    return (len(_unbound_chain_ids(record["unbound1_chains"])) == 1
            and len(_unbound_chain_ids(record["unbound2_chains"])) == 1)


def pilot_key(record: dict[str, str]) -> str:
    material = f"{PILOT_SEED}|{record['bound_pdb'].lower()}".encode()
    return hashlib.sha256(material).hexdigest()


def write_outputs(html_path: Path, out_dir: Path, pilot_count: int, *,
                  expected_html_sha256: str | None = None) -> dict:
    raw = html_path.read_bytes()
    source_sha = hashlib.sha256(raw).hexdigest()
    if expected_html_sha256 is not None and source_sha != expected_html_sha256:
        raise ValueError("Dockground HTML SHA256 does not match frozen source")
    rows = parse_rows(raw)
    out_dir.mkdir(parents=True, exist_ok=True)

    table_path = out_dir / "dockground_set2_source_table.csv"
    with table_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)

    eligible = [r for r in rows if single_chain_pair(r)]
    ranked = sorted(eligible, key=lambda r: (pilot_key(r), r["bound_pdb"]))
    if pilot_count <= 0 or pilot_count > len(ranked):
        raise ValueError("pilot_count must be positive and no larger than eligible count")
    queue = [
        {"queue_rank": rank, "selection_sha256": pilot_key(record), **record}
        for rank, record in enumerate(ranked[:pilot_count], start=1)
    ]
    (out_dir / "dockground_set2_pilot_queue.json").write_text(
        json.dumps(queue, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    provenance = {
        "source_url": SOURCE_URL,
        "archive_url": ARCHIVE_URL,
        "source_html_sha256": source_sha,
        "advertised_archive_complex_count": ADVERTISED_COMPLEX_COUNT,
        "observed_complete_table_rows": len(rows),
        "source_count_discrepancy": len(rows) != ADVERTISED_COMPLEX_COUNT,
        "single_chain_pair_count": len(eligible),
        "pilot_seed": PILOT_SEED,
        "pilot_count": pilot_count,
        "selection_rule": (
            "single-chain receptor and ligand, then sha256(seed|bound_pdb); "
            "no model score, near-native rank, RMSD, or decoy quality used"
        ),
        "status": "candidate queue only; not a frozen paired-pose manifest",
    }
    (out_dir / "dockground_set2_source_provenance.json").write_text(
        json.dumps(provenance, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return provenance


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--html", type=Path, required=True,
                        help="Frozen Dockground Set 2 HTML snapshot")
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--pilot-count", type=int, default=12)
    parser.add_argument("--expected-html-sha256")
    args = parser.parse_args()
    provenance = write_outputs(
        args.html, args.out_dir, args.pilot_count,
        expected_html_sha256=args.expected_html_sha256,
    )
    print(json.dumps(provenance, sort_keys=True))


if __name__ == "__main__":
    main()
