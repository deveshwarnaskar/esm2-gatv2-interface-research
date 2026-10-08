#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import time
import urllib.error
import urllib.request
from pathlib import Path

SEARCH_URL = "https://search.rcsb.org/rcsbsearch/v2/query"


def search_pair(a: str, b: str, retries: int = 4) -> list[str]:
    query = {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": (
                            "rcsb_polymer_entity_container_identifiers."
                            "reference_sequence_identifiers.database_accession"
                        ),
                        "operator": "exact_match",
                        "value": a,
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": (
                            "rcsb_polymer_entity_container_identifiers."
                            "reference_sequence_identifiers.database_accession"
                        ),
                        "operator": "exact_match",
                        "value": b,
                    },
                },
            ],
        },
        "return_type": "entry",
        "request_options": {"return_all_hits": True},
    }
    body = json.dumps(query).encode()
    err: Exception | None = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(
                SEARCH_URL,
                data=body,
                headers={
                    "Content-Type": "application/json",
                    "User-Agent": "cigat-esm2-research/1.0",
                },
            )
            with urllib.request.urlopen(req, timeout=45) as response:
                payload = response.read()
                if response.status == 204 or not payload:
                    return []
                parsed = json.loads(payload)
                return sorted({row["identifier"] for row in parsed.get("result_set", [])})
        except urllib.error.HTTPError as exc:
            if exc.code == 204:
                return []
            err = exc
            if exc.code not in {429, 500, 502, 503, 504}:
                raise
        except Exception as exc:  # pragma: no cover - network path
            err = exc
        time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"RCSB search failed for {a}/{b}: {err}")


def family_map(components: list[dict]) -> dict[str, str]:
    return {
        accession: component["family_id"]
        for component in components
        for accession in component["members"]
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--screen", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--sleep", type=float, default=0.05)
    args = parser.parse_args()

    screen = json.loads(Path(args.screen).read_text())
    clean_units = [u for u in screen["units"] if not u["anchor_tainted"]]
    mutation_family = family_map(screen["mutation_components"])
    partner_family = family_map(screen["partner_components"])

    pairs = sorted(
        {
            tuple(sorted((unit["protein"], partner)))
            for unit in clean_units
            for partner in (unit["increase_partner"], unit["decrease_partner"])
        }
    )
    pair_results: dict[str, dict] = {}
    for index, (a, b) in enumerate(pairs, 1):
        pdb_ids = search_pair(a, b)
        key = f"{a}|{b}"
        pair_results[key] = {
            "accessions": [a, b],
            "pdb_ids": pdb_ids,
            "pdb_entry_count": len(pdb_ids),
        }
        if index % 25 == 0:
            print(f"searched {index}/{len(pairs)} pairs", flush=True)
        time.sleep(args.sleep)

    upper_units = []
    upper_cases = set()
    upper_mutation_families = set()
    upper_partner_families = set()
    for unit in clean_units:
        def lookup(partner: str) -> list[str]:
            a, b = sorted((unit["protein"], partner))
            return pair_results[f"{a}|{b}"]["pdb_ids"]

        up_entries = lookup(unit["increase_partner"])
        down_entries = lookup(unit["decrease_partner"])
        if not up_entries or not down_entries:
            continue
        upper_units.append(
            {
                **unit,
                "increase_pdb_ids": up_entries,
                "decrease_pdb_ids": down_entries,
            }
        )
        upper_cases.add(unit["case_key"])
        upper_mutation_families.add(mutation_family[unit["protein"]])
        upper_partner_families.add(partner_family[unit["increase_partner"]])
        upper_partner_families.add(partner_family[unit["decrease_partner"]])

    counts = {
        "clean_units_input": len(clean_units),
        "unique_protein_partner_pairs": len(pairs),
        "pairs_with_any_rcsb_entry": sum(bool(v["pdb_ids"]) for v in pair_results.values()),
        "upper_bound_paired_units": len(upper_units),
        "upper_bound_mutation_publication_cases": len(upper_cases),
        "upper_bound_mutated_family_components": len(upper_mutation_families),
        "upper_bound_partner_family_components": len(upper_partner_families),
    }
    primary_minimums = {
        "mutation_publication_cases": 20,
        "mutated_family_components": 8,
        "partner_family_components": 12,
    }
    impossible_from_cooccurrence_upper_bound = (
        counts["upper_bound_mutation_publication_cases"] < primary_minimums["mutation_publication_cases"]
        or counts["upper_bound_mutated_family_components"] < primary_minimums["mutated_family_components"]
        or counts["upper_bound_partner_family_components"] < primary_minimums["partner_family_components"]
    )
    result = {
        "schema_version": 1,
        "source": "RCSB Search API exact UniProt accession co-occurrence",
        "score_blind_structure_discovery": True,
        "model_outputs_read": False,
        "novelty_claim": "NONE",
        "counts": counts,
        "primary_minimums": primary_minimums,
        "primary_gate_impossible_from_cooccurrence_upper_bound": impossible_from_cooccurrence_upper_bound,
        "important_limitation": (
            "RCSB entry co-occurrence is only an upper bound. It does not establish same biological assembly, "
            "experimental method/resolution, mutation-site mapping/contact, or paired-backbone RMSD eligibility."
        ),
        "pair_results": pair_results,
        "upper_bound_paired_units": upper_units,
    }
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "counts": counts,
        "primary_gate_impossible_from_cooccurrence_upper_bound": impossible_from_cooccurrence_upper_bound,
    }, sort_keys=True))


if __name__ == "__main__":
    main()
