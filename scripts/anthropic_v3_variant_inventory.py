"""All-lineage source feasibility inventory, not a model benchmark."""

from __future__ import annotations

import argparse
import json
import zipfile
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

from anthropic_v3_metadata_screen import get_archive, table


MAX_PAIRS = 50_000


def strict(row: dict) -> str:
    if row["twist_measured"] is not True or row["twist_on_plate"] is not True:
        return "other"
    if row["adaptyv_binding"] == row["twist_binding"] == "binder":
        return "both_bind"
    if row["adaptyv_binding"] == row["twist_binding"] == "non_binder":
        return "neither_bind"
    return "other"


def run(archive_path: Path) -> dict:
    with zipfile.ZipFile(archive_path) as archive:
        designs = table(archive, "tables/design_summary.parquet", [
            "uuid", "target", "sequence", "adaptyv_binding", "twist_binding",
        ])
        steps = table(archive, "tables/insilico/provenance_steps.parquet", [
            "uuid", "step_index", "ancestor_design_id",
        ])
        wetlab = table(archive, "tables/wetlab/summary.parquet", [
            "uuid", "twist_measured", "twist_on_plate",
        ])
    first = steps.loc[steps.step_index.eq(0), ["uuid", "ancestor_design_id"]]
    if first.uuid.duplicated().any() or designs.uuid.duplicated().any() or wetlab.uuid.duplicated().any():
        raise ValueError("nonunique design, assay or first-step UUID")
    joined = designs.merge(first, on="uuid", how="left", validate="one_to_one")
    joined = joined.merge(wetlab, on="uuid", validate="one_to_one")
    if len(joined) != 1440:
        raise ValueError("source inventory count or wet-lab join changed")
    joined = joined.loc[joined.target.ne("Mature GDF-8") & joined.ancestor_design_id.notna()]
    totals = Counter()
    target_stats = defaultdict(Counter)
    listed = []
    seen = set()
    for (target, ancestor), frame in joined.groupby(["target", "ancestor_design_id"], sort=True):
        rows = frame.sort_values("uuid").to_dict(orient="records")
        distinct = len({r["sequence"] for r in rows})
        if distinct < 2:
            continue
        totals["groups"] += 1
        target_stats[target]["groups"] += 1
        for a, b in combinations(rows, 2):
            if a["sequence"] == b["sequence"]:
                continue
            ids = (a["uuid"], b["uuid"])
            if ids in seen:
                raise ValueError("duplicate pair UUIDs")
            seen.add(ids)
            if len(seen) > MAX_PAIRS:
                raise ValueError("pair enumeration exceeds frozen 50,000 cap")
            if len(a["sequence"]) != len(b["sequence"]):
                totals["unequal_length"] += 1
                target_stats[target]["unequal_length"] += 1
                continue
            distance = sum(x != y for x, y in zip(a["sequence"], b["sequence"]))
            cats = {strict(a), strict(b)}
            contrast = cats == {"both_bind", "neither_bind"}
            totals["equal_length_pairs"] += 1
            target_stats[target]["equal_length_pairs"] += 1
            for key, ok in (("one_aa", distance == 1), ("two_aa", distance == 2),
                            ("up_to_three_aa", distance <= 3), ("strict_contrast", contrast),
                            ("strict_contrast_up_to_three_aa", contrast and distance <= 3),
                            ("strict_contrast_one_aa", contrast and distance == 1)):
                if ok:
                    totals[key] += 1
                    target_stats[target][key] += 1
            if distance <= 3 or contrast:
                listed.append({"target": str(target), "ancestor_design_id": str(ancestor),
                               "uuids": list(ids), "sequence_differences": distance,
                               "strict_categories": [strict(a), strict(b)],
                               "strict_contrast": contrast})
    return {
        "protocol": "ANTHROPIC_V3_ALL_LINEAGE_VARIANT_INVENTORY_FREEZE_20261007",
        "source_archive_sha256": "bb7d45f9957bee70e715191566577d59e69363e42f18981aa96468b4b6547dec",
        "counts": dict(totals),
        "by_target": {t: dict(v) for t, v in sorted(target_stats.items())},
        "small_distance_or_strict_contrast_pairs": listed,
        "interpretation": "Root lineage only; backbone/pose, construct, quality and family unverified. Retrospective feasibility, no causal mutation effect or model evaluation.",
    }


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--archive", type=Path, required=True)
    p.add_argument("--download", action="store_true")
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    get_archive(args.archive, args.download)
    result = run(args.archive)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
