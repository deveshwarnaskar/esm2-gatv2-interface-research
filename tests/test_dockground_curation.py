import csv
import hashlib
import importlib.util
import json
from pathlib import Path

import pytest


SCRIPT = Path(__file__).parents[1] / "scripts" / "curate_dockground_set2.py"
SPEC = importlib.util.spec_from_file_location("curate_dockground_set2", SCRIPT)
dg = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(dg)


def _row(pdb, u1="A:A", u2="A:B", rank="1"):
    values = ["decoys", rank, "10.0", "3.0", pdb, "A:B", "1abc", u1,
              "0.5", "2def", u2, "0.6"]
    return "<tr>" + "".join(f"<td>{x}</td>" for x in values) + "</tr>"


def _html(*rows):
    return ("<html><body><table>" + "".join(rows) + "</table></body></html>").encode()


def test_parse_rows_ignores_headers_and_preserves_complete_rows():
    raw = _html("<tr><th>header</th></tr>", _row("1ABC"), _row("2def"))
    rows = dg.parse_rows(raw)
    assert [r["bound_pdb"] for r in rows] == ["1abc", "2def"]
    assert rows[0]["unbound1_chains"] == "A:A"


def test_duplicate_bound_pdb_is_rejected():
    with pytest.raises(ValueError, match="duplicate bound PDB"):
        dg.parse_rows(_html(_row("1abc"), _row("1ABC", rank="2")))


def test_single_chain_filter_uses_unbound_side_before_colon():
    one = dg.parse_rows(_html(_row("1abc")))[0]
    multi = dg.parse_rows(_html(_row("2def", u1="AB:AB")))[0]
    assert dg.single_chain_pair(one)
    assert not dg.single_chain_pair(multi)


def test_write_outputs_is_score_blind_and_hash_deterministic(tmp_path):
    raw = _html(
        _row("4abc", rank="999"),
        _row("1abc", rank="1"),
        _row("3abc", rank="50", u2="AB:AB"),
        _row("2abc", rank="2"),
    )
    html = tmp_path / "source.html"
    html.write_bytes(raw)
    out = tmp_path / "out"
    provenance = dg.write_outputs(html, out, 2)

    eligible = dg.parse_rows(raw)
    eligible = [r for r in eligible if dg.single_chain_pair(r)]
    expected = sorted(eligible, key=lambda r: (dg.pilot_key(r), r["bound_pdb"]))[:2]
    queue = json.loads((out / "dockground_set2_pilot_queue.json").read_text())
    assert [q["bound_pdb"] for q in queue] == [r["bound_pdb"] for r in expected]
    assert provenance["observed_complete_table_rows"] == 4
    assert provenance["single_chain_pair_count"] == 3
    assert provenance["source_count_discrepancy"]

    with (out / "dockground_set2_source_table.csv").open(newline="") as handle:
        table = list(csv.DictReader(handle))
    assert len(table) == 4


def test_frozen_source_hash_is_enforced(tmp_path):
    html = tmp_path / "source.html"
    raw = _html(_row("1abc"))
    html.write_bytes(raw)
    good = hashlib.sha256(raw).hexdigest()
    dg.write_outputs(html, tmp_path / "good", 1, expected_html_sha256=good)
    with pytest.raises(ValueError, match="SHA256"):
        dg.write_outputs(html, tmp_path / "bad", 1, expected_html_sha256="0" * 64)
