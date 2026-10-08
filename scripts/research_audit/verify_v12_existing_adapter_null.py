#!/usr/bin/env python3
from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path

import torch

from interface_esm.adapter import CrossInterfaceAdapter
from interface_esm.graph import InterfaceGraph


def expanded_edge_slot_graph(
    original: InterfaceGraph, target: torch.Tensor
) -> tuple[InterfaceGraph, torch.Tensor, list[list[int]]]:
    """Represent every interface edge as its own source slot.

    This leaves the observed adapter computation unchanged because each edge slot
    receives the hidden state of its original source residue. It also lets the
    null orbit permute source hidden states *within each binder neighbourhood*
    while holding edge geometry and receiver identity fixed.
    """
    src, dst = original.edge_index
    n_edges = src.numel()
    slot_graph = InterfaceGraph(
        edge_index=torch.stack((torch.arange(n_edges, dtype=torch.long), dst.clone())),
        edge_features=original.edge_features.clone(),
        n_target=n_edges,
        n_binder=original.n_binder,
    )
    slot_graph.validate()
    slot_target = target[src].clone()
    groups: list[list[int]] = []
    for binder_idx in range(original.n_binder):
        groups.append(torch.where(dst == binder_idx)[0].tolist())
    return slot_graph, slot_target, groups


def orbit_targets(slot_target: torch.Tensor, groups: list[list[int]]):
    local_perms = [list(itertools.permutations(g)) for g in groups]
    for choice in itertools.product(*local_perms):
        out = slot_target.clone()
        for original_slots, permuted_slots in zip(groups, choice):
            # Each binder retains exactly the same multiset of target hidden states.
            out[original_slots] = slot_target[list(permuted_slots)]
        yield out


def centered_output(
    adapter: CrossInterfaceAdapter,
    binder: torch.Tensor,
    slot_target: torch.Tensor,
    slot_graph: InterfaceGraph,
    groups: list[list[int]],
) -> tuple[torch.Tensor, torch.Tensor, int]:
    actual = adapter(binder, slot_target, slot_graph)
    null_outputs = [adapter(binder, t, slot_graph) for t in orbit_targets(slot_target, groups)]
    null_mean = torch.stack(null_outputs).mean(dim=0)
    return actual - null_mean, actual, len(null_outputs)


def make_problem(seed: int, dim: int, edge_dim: int):
    torch.manual_seed(seed)
    binder = torch.randn(2, dim, dtype=torch.float64)
    target = torch.randn(4, dim, dtype=torch.float64)
    # Two three-edge binder neighbourhoods; target 1 and 2 participate in both.
    src = torch.tensor([0, 1, 2, 1, 2, 3], dtype=torch.long)
    dst = torch.tensor([0, 0, 0, 1, 1, 1], dtype=torch.long)
    edge_features = torch.randn(6, edge_dim, dtype=torch.float64)
    graph = InterfaceGraph(torch.stack((src, dst)), edge_features, 4, 2)
    graph.validate()
    return binder, target, graph


def configure_adapter(seed: int, attention: str, dim: int, edge_dim: int, hidden_dim: int):
    torch.manual_seed(seed)
    adapter = CrossInterfaceAdapter(
        dim=dim, edge_dim=edge_dim, hidden_dim=hidden_dim, attention=attention
    ).double()
    with torch.no_grad():
        adapter.gate.fill_(1.0)
    return adapter


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", required=True)
    ap.add_argument("--seed", type=int, default=37)
    args = ap.parse_args()

    dim, edge_dim, hidden_dim = 8, 5, 7
    binder, target, graph = make_problem(args.seed, dim, edge_dim)
    slot_graph, slot_target, groups = expanded_edge_slot_graph(graph, target)

    mean_adapter = configure_adapter(args.seed + 1, "mean", dim, edge_dim, hidden_dim)
    gatv2_adapter = configure_adapter(args.seed + 2, "gatv2", dim, edge_dim, hidden_dim)

    # This is a pure architecture/math check; no gradients are required.
    with torch.no_grad():
        # Expanded edge-slot representation must exactly reproduce the observed path.
        mean_original = mean_adapter(binder, target, graph)
        mean_expanded = mean_adapter(binder, slot_target, slot_graph)
        gatv2_original = gatv2_adapter(binder, target, graph)
        gatv2_expanded = gatv2_adapter(binder, slot_target, slot_graph)

        mean_centered, _, orbit_size = centered_output(
            mean_adapter, binder, slot_target, slot_graph, groups
        )
        gatv2_centered, _, _ = centered_output(
            gatv2_adapter, binder, slot_target, slot_graph, groups
        )

        # The existing zero-start contract must remain exact for the centered branch.
        gatv2_adapter.gate.zero_()
        zero_centered, zero_actual, _ = centered_output(
            gatv2_adapter, binder, slot_target, slot_graph, groups
        )

    tol = 1e-11
    report = {
        "schema_version": 1,
        "seed": args.seed,
        "novelty_claim": "NONE",
        "biological_model_fit": False,
        "architecture_gate": "existing CrossInterfaceAdapter registration-null compatibility",
        "null_orbit": "independent permutations of source hidden states within each binder incoming-edge neighbourhood; edge geometry and receiver identity fixed",
        "orbit_size": orbit_size,
        "checks": {
            "mean_original_vs_expanded_max_abs": float((mean_original - mean_expanded).abs().max()),
            "gatv2_original_vs_expanded_max_abs": float((gatv2_original - gatv2_expanded).abs().max()),
            "mean_centered_norm": float(mean_centered.norm()),
            "gatv2_centered_norm": float(gatv2_centered.norm()),
            "zero_gate_centered_norm": float(zero_centered.norm()),
            "zero_gate_actual_vs_binder_max_abs": float((zero_actual - binder).abs().max()),
        },
        "assertions": {
            "edge_slot_expansion_preserves_mean_observed_path": bool(
                torch.allclose(mean_original, mean_expanded, atol=tol, rtol=tol)
            ),
            "edge_slot_expansion_preserves_gatv2_observed_path": bool(
                torch.allclose(gatv2_original, gatv2_expanded, atol=tol, rtol=tol)
            ),
            "mean_main_effect_control_cancels_over_registration_orbit": bool(
                mean_centered.norm().item() <= tol
            ),
            "gatv2_joint_registration_response_can_survive": bool(
                gatv2_centered.norm().item() > 1e-7
            ),
            "zero_start_gate_kills_registration_centered_branch": bool(
                zero_centered.norm().item() <= tol
            ),
            "zero_start_gate_recovers_input_binder_exactly": bool(
                torch.allclose(zero_actual, binder, atol=tol, rtol=tol)
            ),
        },
        "interpretation": [
            "The existing CIGAT adapter can be evaluated on a matched registration-null orbit without changing the observed forward path.",
            "With mean attention, target-value and edge-value main effects cancel exactly because each binder sees the same target-state multiset and the same geometry slots under every null permutation.",
            "GATv2 can retain a nonzero registration-sensitive residual because its attention score couples target state, binder query and edge geometry.",
            "The zero-start gate remains an exact identity, so adding the centered branch need not perturb frozen ESM-2 at initialization.",
            "This is an architecture wiring/math gate only; it does not establish novelty or usefulness."
        ],
    }
    report["all_assertions_pass"] = all(report["assertions"].values())

    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps(report, indent=2, sort_keys=True))
    if not report["all_assertions_pass"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
