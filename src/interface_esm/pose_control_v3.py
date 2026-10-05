"""Amended exploratory rigid-pose control (v3); preserve strict v1 evidence.

A deterministic label-blind search rotates/translates the observed target as one
rigid body. Matching tolerances are approximate and every attained imbalance is
reported. This is a new feasibility protocol, not the original registered arm.
"""
from dataclasses import dataclass, replace
import hashlib
import json
import math
import torch
from .diagnostic_model import GraphPair, diagnostic_graph
from .pose_control import _stats


@dataclass(frozen=True)
class PoseMatchV3:
    graph: GraphPair
    audit: dict


def _rotate(axis, angle):
    axis = axis / axis.norm()
    x, y, z = axis
    k = torch.stack((torch.stack((x*0, -z, y)),
                     torch.stack((z, y*0, -x)),
                     torch.stack((-y, x, z*0))))
    eye = torch.eye(3, dtype=axis.dtype, device=axis.device)
    return eye + torch.sin(angle)*k + (1-torch.cos(angle))*(k@k)


def matched_wrong_pose_v3(pair, connectivity="8", geometry="ca", *,
                          seed=20260929, attempts=256,
                          min_interface_rmsd=2.5,
                          max_edge_fraction_error=0.20,
                          max_mean_interface_receiver_degree_error=1.0,
                          max_distance_quantile_error=1.5):
    """Return the first valid physical decoy or fail closed.

    All bounds are fixed before reading model outcomes. A real target rigid
    motion preserves internal covalent geometry. CA and frame features are
    regenerated from the altered pose, never permuted. The native binder
    sequence is not consulted by candidate selection.
    """
    pair.target.validate()
    pair.binder.validate()
    if (attempts < 1 or min_interface_rmsd <= 0 or
            not 0 <= max_edge_fraction_error < 1 or
            max_mean_interface_receiver_degree_error < 0 or max_distance_quantile_error < 0):
        raise ValueError("Invalid v3 search or matching rule")
    native = diagnostic_graph(pair.target, pair.binder, connectivity, geometry)
    if native.edge_index.shape[1] == 0:
        raise ValueError("Native graph has no contacts")
    observed = pair.target.atom_mask[:, 1]
    native_contact = native.edge_index[0].unique()
    pivot = pair.target.backbone[native_contact, 1].mean(0)
    native_degree, native_distance = _stats(native, len(pair.binder.sequence))
    native_receiver_mask = native_degree > 0
    native_edges = native.edge_index.shape[1]
    ident = str(pair.example_id)
    hashed = hashlib.sha256(json.dumps([seed, ident, "v3"]).encode()).digest()
    generator = torch.Generator().manual_seed(int.from_bytes(hashed[:8], "big"))
    best = None
    for trial in range(attempts):
        axis = torch.randn(3, generator=generator, dtype=pivot.dtype).to(pivot.device)
        if axis.norm() < 1e-8:
            continue
        # Signed angles of 20..70 degrees; preserve a meaningful perturbation.
        angle_u = torch.rand((), generator=generator, dtype=pivot.dtype).to(pivot.device)
        angle = (20 + 50*angle_u) * (math.pi/180)
        sign = -1 if trial % 2 else 1
        rot = _rotate(axis, sign*angle)
        offset = torch.randn(3, generator=generator, dtype=pivot.dtype).to(pivot.device)
        offset = offset / offset.norm().clamp_min(1e-8)
        magnitude = 1.5*torch.rand((), generator=generator, dtype=pivot.dtype).to(pivot.device)
        moved = (pair.target.backbone - pivot) @ rot.T + pivot + offset*magnitude
        displaced = moved[native_contact, 1] - pair.target.backbone[native_contact, 1]
        interface_rmsd = float(displaced.square().sum(-1).mean().sqrt())
        if interface_rmsd < min_interface_rmsd:
            continue
        graph = diagnostic_graph(replace(pair.target, backbone=moved),
                                 pair.binder, connectivity, geometry)
        if graph.edge_index.shape[1] == 0:
            continue
        degree, distance = _stats(graph, len(pair.binder.sequence))
        edge_fraction_error = abs(graph.edge_index.shape[1]-native_edges)/native_edges
        contact_mask_match = bool(torch.equal(degree > 0, native_receiver_mask))
        degree_error = float((degree[native_receiver_mask]-native_degree[native_receiver_mask]).abs().float().mean())
        quantiles = torch.linspace(0, 1, 11, device=distance.device)
        distance_error = float((torch.quantile(distance, quantiles) -
                                torch.quantile(native_distance, quantiles)).abs().max())
        # Compare per-receiver RBF sums, which are the observable geometry
        # when all target states are zero. A source-only permutation fails this.
        native_sum = torch.zeros((len(pair.binder.sequence), 16), dtype=native.edge_features.dtype)
        decoy_sum = torch.zeros_like(native_sum)
        native_sum.index_add_(0, native.edge_index[1], native.edge_features[:, :16])
        decoy_sum.index_add_(0, graph.edge_index[1], graph.edge_features[:, :16])
        changed = not torch.allclose(native_sum, decoy_sum, atol=1e-5)
        imbalance = (edge_fraction_error, degree_error, distance_error)
        if best is None or imbalance < best:
            best = imbalance
        if (changed and contact_mask_match and edge_fraction_error <= max_edge_fraction_error and
                degree_error <= max_mean_interface_receiver_degree_error and
                distance_error <= max_distance_quantile_error):
            audit = dict(example_id=ident, seed=seed, trial=trial,
                         native_edges=native_edges, wrong_pose_edges=graph.edge_index.shape[1],
                         edge_fraction_error=edge_fraction_error,
                         mean_interface_receiver_degree_error=degree_error,
                         native_interface_receiver_count=int(native_receiver_mask.sum()),
                         interface_receiver_mask_equal=True,
                         distance_quantile_error=distance_error,
                         interface_rmsd=interface_rmsd,
                         changed_receiver_features=True,
                         target_observed_ca=int(observed.sum()),
                         binder_observed_ca=int(pair.binder.atom_mask[:, 1].sum()),
                         connectivity=connectivity, geometry=geometry)
            intra = diagnostic_graph(pair.binder, pair.binder,
                                     connectivity, geometry, intra=True)
            return PoseMatchV3(GraphPair(graph, intra), audit)
    raise ValueError(f"No v3 matched wrong pose for {ident} in {attempts} trials; "
                     f"best imbalance={best}")
