#!/usr/bin/env python3
"""Read pinned family-screen outputs; verify aggregates without source/model reruns.

Outputs counts and split-feasibility only. Does not emit case identities or scores.
"""
import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path


EXPECTED = {
    "screen.json": "91c2cf8f812b6d0c8a9bd44e2bb2fb1ba69f817ed56caf4ae5c57d3b9f8290fa",
    "summary.json": "07e72319fb3f2d5fb901e244524793e668ff5d4628925ba065d29ccb78fb21c6",
}


def verify(directory):
    hashes = {}
    data = {}
    for name, expected in EXPECTED.items():
        payload = (directory / name).read_bytes()
        digest = hashlib.sha256(payload).hexdigest()
        if digest != expected:
            raise ValueError(f"Pinned source checksum mismatch: {name}")
        hashes[name] = digest
        data[name] = json.loads(payload)
    screen, summary = data["screen.json"], data["summary.json"]
    assert screen["summary"] == summary
    units = screen["units"]
    clean = [u for u in units if not u["anchor_tainted"]]
    mutations = {u["protein"] for u in clean}
    partners = {u[k] for u in clean for k in ["increase_partner", "decrease_partner"]}
    cases = {u["case_key"] for u in clean}
    assert len({(u["case_key"],u["increase_partner"],u["decrease_partner"]) for u in units}) == len(units)
    maps = {}
    for kind, key, used in [("m", "mutation_components", mutations), ("p", "partner_components", partners)]:
        mapping = {}
        family_ids = set()
        for c in screen[key]:
            assert c["family_id"] not in family_ids
            family_ids.add(c["family_id"])
            for member in c["members"]:
                assert member not in mapping
                mapping[member] = kind + ":" + c["family_id"]
        assert set(mapping) == used
        maps[kind] = mapping

    parent = {}
    def find(x):
        parent.setdefault(x, x)
        if parent[x] != x:
            parent[x] = find(parent[x])
        return parent[x]
    def union(a,b):
        a,b=find(a),find(b)
        if a!=b: parent[b]=a
    for u in clean:
        m=maps["m"][u["protein"]]
        for k in ["increase_partner", "decrease_partner"]:
            union(m,maps["p"][u[k]])
    groups = {}
    for node in parent:
        groups.setdefault(find(node),set()).add(node)
    sizes = sorted((sum(n.startswith("m:") for n in nodes),sum(n.startswith("p:") for n in nodes)) for nodes in groups.values())
    committed_sizes = sorted((x["mutation_families"],x["partner_families"]) for x in screen["data_components"])
    assert sizes == committed_sizes

    seq = screen["sequence_screen"]
    for u in units:
        expected_taint=any(seq[u[k]]["anchor_tainted"] for k in ["protein","increase_partner","decrease_partner"])
        assert expected_taint == u["anchor_tainted"]
    observed = {
        "candidate_sign_reversal_units":len(units), "clean_sign_reversal_units":len(clean),
        "clean_mutated_proteins":len(mutations), "clean_partner_proteins":len(partners),
        "clean_mutation_publication_cases":len(cases),
        "clean_mutated_protein_family_components":len(screen["mutation_components"]),
        "clean_partner_family_components":len(screen["partner_components"]),
        "data_connected_components":len(groups), "excluded_cases":len(screen["excluded_cases"]),
        "needed_resolved_accessions":len(seq),
        "anchor_tainted_accessions":sum(v["anchor_tainted"] for v in seq.values()),
        "anchor_clean_accessions":sum(not v["anchor_tainted"] for v in seq.values()),
        "resolved_all_uniprot_cases":len({u["case_key"] for u in units}),
    }
    for k,v in observed.items(): assert summary["counts"][k] == v, k
    assert summary["counts"]["source_cases"] == observed["resolved_all_uniprot_cases"]+observed["excluded_cases"]

    # Independent subset feasibility over whole joint components.
    # Keep exact counts; no capped DP and no family can cross the reserve boundary.
    states = {(0,0)}
    for dm,dp in sizes:
        states |= {(m+dm,p+dp) for m,p in states}
    minm = summary["minimums"]
    totalm=sum(m for m,p in sizes);totalp=sum(p for m,p in sizes)
    feasible = sorted((m,p) for m,p in states if
                      m>=minm["confirmation_mutated_families"] and
                      p>=minm["confirmation_partner_families"] and
                      totalm-m>=minm["remaining_mutated_families"] and
                      totalp-p>=minm["remaining_partner_families"])
    conditions={
        "at_least_8_mutated_family_components":totalm>=minm["mutated_family_components"],
        "at_least_12_partner_family_components":totalp>=minm["partner_family_components"],
        "at_least_20_clean_cases":len(cases)>=minm["clean_cases"],
        "confirmation_split_feasible":bool(feasible),
    }
    assert conditions == summary["gate_conditions"] and all(conditions.values())
    return {"schema_version":1,"scope":"committed_aggregate_validation_only",
            "pinned_commit":"743cd0b8ba73334a2d01497295b5cb0e433acfe6",
            "source_sha256":hashes,"verified_counts":observed,
            "joint_component_size_histogram":[{"mutated_families":m,"partner_families":p,"components":n}
                                              for (m,p),n in sorted(Counter(sizes).items())],
            "gate_conditions":conditions,"feasible_reserve_count_pairs":len(feasible),
            "smallest_feasible_reserve_counts":list(feasible[0]),
            "homology_alignments_reproduced":False,"structure_eligibility_verified":False,
            "all_checks_passed":True}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-directory",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args();result=verify(a.source_directory)
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"all_checks_passed":True,"output":str(a.output)}))


if __name__=="__main__":main()
