#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
import json
from collections import defaultdict
from pathlib import Path


class DSU:
    def __init__(self, n: int):
        self.parent = list(range(n))

    def find(self, i: int) -> int:
        while self.parent[i] != i:
            self.parent[i] = self.parent[self.parent[i]]
            i = self.parent[i]
        return i

    def union(self, a: int, b: int) -> None:
        a, b = self.find(a), self.find(b)
        if a != b:
            self.parent[b] = a


def family_map(components: list[dict]) -> dict[str, str]:
    return {
        accession: component["family_id"]
        for component in components
        for accession in component["members"]
    }


def stable_json(value) -> str:
    return json.dumps(value, sort_keys=True, separators=(",", ":"))


def component_id(nodes: list[str]) -> str:
    return hashlib.sha256(stable_json(sorted(nodes)).encode()).hexdigest()[:20]


def choose_partition(
    components: list[dict],
    target_units: int,
    min_mutation_families: int,
    min_partner_families: int,
    leave_mutation_families: int,
    leave_partner_families: int,
) -> set[str]:
    total_m = sum(c["mutation_family_count"] for c in components)
    total_p = sum(c["partner_family_count"] for c in components)

    # DP keeps one deterministic subset per additive (unit, mutation-family, partner-family) state.
    # Connected components make these counts exactly additive without family leakage.
    states: dict[tuple[int, int, int], tuple[str, ...]] = {(0, 0, 0): ()}
    for component in sorted(components, key=lambda c: c["component_id"]):
        du = component["unit_count"]
        dm = component["mutation_family_count"]
        dp = component["partner_family_count"]
        cid = component["component_id"]
        updates = dict(states)
        for (units, m_count, p_count), subset in states.items():
            state = (units + du, m_count + dm, p_count + dp)
            candidate = subset + (cid,)
            prior = updates.get(state)
            if prior is None or candidate < prior:
                updates[state] = candidate
        states = updates

    feasible = []
    for (units, m_count, p_count), subset in states.items():
        if m_count < min_mutation_families or p_count < min_partner_families:
            continue
        if total_m - m_count < leave_mutation_families:
            continue
        if total_p - p_count < leave_partner_families:
            continue
        # Objective prioritizes unit-count target, then avoids unnecessarily large family capture,
        # then deterministic component IDs.
        objective = (
            abs(units - target_units),
            abs(m_count - min_mutation_families),
            abs(p_count - min_partner_families),
            len(subset),
            subset,
        )
        feasible.append((objective, subset))
    if not feasible:
        raise RuntimeError("no partition satisfies the frozen family constraints")
    feasible.sort(key=lambda x: x[0])
    return set(feasible[0][1])


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--screen", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    screen = json.loads(Path(args.screen).read_text())
    clean_units = [u for u in screen["units"] if not u["anchor_tainted"]]
    mutation_family = family_map(screen["mutation_components"])
    partner_family = family_map(screen["partner_components"])

    node_index: dict[str, int] = {}
    nodes: list[str] = []

    def index(node: str) -> int:
        if node not in node_index:
            node_index[node] = len(nodes)
            nodes.append(node)
        return node_index[node]

    # Allocate nodes first so DSU size is fixed.
    unit_nodes = []
    for unit in clean_units:
        m_node = "M:" + mutation_family[unit["protein"]]
        p_up = "P:" + partner_family[unit["increase_partner"]]
        p_down = "P:" + partner_family[unit["decrease_partner"]]
        unit_nodes.append((unit, m_node, p_up, p_down))
        for node in (m_node, p_up, p_down):
            index(node)

    dsu = DSU(len(nodes))
    for _, m_node, p_up, p_down in unit_nodes:
        dsu.union(index(m_node), index(p_up))
        dsu.union(index(m_node), index(p_down))

    grouped_nodes: dict[int, set[str]] = defaultdict(set)
    for node in nodes:
        grouped_nodes[dsu.find(index(node))].add(node)
    grouped_units: dict[int, list[dict]] = defaultdict(list)
    for unit, m_node, _, _ in unit_nodes:
        grouped_units[dsu.find(index(m_node))].append(unit)

    components = []
    for root, node_set in grouped_nodes.items():
        node_list = sorted(node_set)
        units = grouped_units[root]
        components.append(
            {
                "component_id": component_id(node_list),
                "nodes": node_list,
                "unit_count": len(units),
                "mutation_family_count": sum(n.startswith("M:") for n in node_list),
                "partner_family_count": sum(n.startswith("P:") for n in node_list),
                "units": units,
            }
        )
    components.sort(key=lambda c: c["component_id"])

    total_units = len(clean_units)
    target_each = round(total_units * 0.20)

    confirmation_ids = choose_partition(
        components,
        target_units=target_each,
        min_mutation_families=3,
        min_partner_families=4,
        leave_mutation_families=8,  # preserve dev minimum plus train minimum
        leave_partner_families=12,
    )
    remaining = [c for c in components if c["component_id"] not in confirmation_ids]
    development_ids = choose_partition(
        remaining,
        target_units=target_each,
        min_mutation_families=3,
        min_partner_families=4,
        leave_mutation_families=5,
        leave_partner_families=8,
    )
    train_ids = {
        c["component_id"]
        for c in components
        if c["component_id"] not in confirmation_ids | development_ids
    }

    partition_by_component = {
        **{cid: "confirmation" for cid in confirmation_ids},
        **{cid: "development" for cid in development_ids},
        **{cid: "train" for cid in train_ids},
    }

    rows = []
    for component in components:
        partition = partition_by_component[component["component_id"]]
        for unit in component["units"]:
            unit_key = stable_json(
                {
                    "case_key": unit["case_key"],
                    "increase_partner": unit["increase_partner"],
                    "decrease_partner": unit["decrease_partner"],
                }
            )
            digest = hashlib.sha256(unit_key.encode()).hexdigest()
            first_is_increase = int(digest[-1], 16) % 2 == 0
            partner_1 = unit["increase_partner"] if first_is_increase else unit["decrease_partner"]
            partner_0 = unit["decrease_partner"] if first_is_increase else unit["increase_partner"]
            label = 1 if first_is_increase else 0
            rows.append(
                {
                    "row_id": digest[:24],
                    "component_id": component["component_id"],
                    "partition": partition,
                    "case_key": unit["case_key"],
                    "protein": unit["protein"],
                    "position": unit["position"],
                    "wt": unit["wt"],
                    "mut": unit["mut"],
                    "pmid": unit["pmid"],
                    "partner_1": partner_1,
                    "partner_0": partner_0,
                    "label_first_is_increase": label,
                    "mutation_family": mutation_family[unit["protein"]],
                    "partner_1_family": partner_family[partner_1],
                    "partner_0_family": partner_family[partner_0],
                }
            )
    rows.sort(key=lambda row: row["row_id"])

    def stats(partition: str) -> dict:
        subset = [r for r in rows if r["partition"] == partition]
        return {
            "units": len(subset),
            "cases": len({r["case_key"] for r in subset}),
            "components": len({r["component_id"] for r in subset}),
            "mutation_families": len({r["mutation_family"] for r in subset}),
            "partner_families": len(
                {r["partner_1_family"] for r in subset}
                | {r["partner_0_family"] for r in subset}
            ),
            "label_1": sum(r["label_first_is_increase"] == 1 for r in subset),
            "label_0": sum(r["label_first_is_increase"] == 0 for r in subset),
        }

    partition_stats = {name: stats(name) for name in ("train", "development", "confirmation")}
    # Assert no family leakage.
    for left, right in (("train", "development"), ("train", "confirmation"), ("development", "confirmation")):
        lrows = [r for r in rows if r["partition"] == left]
        rrows = [r for r in rows if r["partition"] == right]
        lm = {r["mutation_family"] for r in lrows}
        rm = {r["mutation_family"] for r in rrows}
        lp = {r["partner_1_family"] for r in lrows} | {r["partner_0_family"] for r in lrows}
        rp = {r["partner_1_family"] for r in rrows} | {r["partner_0_family"] for r in rrows}
        if lm & rm or lp & rp:
            raise AssertionError(f"family leakage between {left} and {right}")

    output = {
        "schema_version": 1,
        "source": args.screen,
        "novelty_claim": "NONE",
        "model_scores_seen": False,
        "orientation_uses_outcome": False,
        "component_count": len(components),
        "partition_stats": partition_stats,
        "components": [
            {
                key: value
                for key, value in component.items()
                if key != "units"
            }
            | {"partition": partition_by_component[component["component_id"]]}
            for component in components
        ],
        "rows": rows,
    }
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(output, indent=2, sort_keys=True) + "\n")
    print(json.dumps(partition_stats, sort_keys=True))


if __name__ == "__main__":
    main()
