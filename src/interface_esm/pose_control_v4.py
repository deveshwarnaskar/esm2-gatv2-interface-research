"""Exploratory V4 rigid interface-plane slide control.

Preserves V1/V2/V3 evidence. This label-blind, bounded transform searches
surface-tangential target slides rather than unconstrained SO(3) rotations.
"""
from dataclasses import dataclass, replace
import hashlib
import math
import torch
from .diagnostic_model import GraphPair, diagnostic_graph
from .pose_control import _stats
from .pose_control_v2 import _rotate


@dataclass(frozen=True)
class PoseMatchV4:
    graph: GraphPair
    audit: dict


def matched_wrong_pose_v4(pair, connectivity="8", geometry="ca", *,
                          seed=20260929, attempts=256,
                          min_interface_rmsd=2.5,
                          max_edge_fraction_error=0.20,
                          max_mean_interface_receiver_degree_error=1.0,
                          max_distance_quantile_error=1.5):
    pair.target.validate()
    pair.binder.validate()
    if (attempts < 1 or min_interface_rmsd <= 0 or
            not 0 <= max_edge_fraction_error < 1 or
            max_mean_interface_receiver_degree_error < 0 or
            max_distance_quantile_error < 0):
        raise ValueError("Invalid V4 bounds")
    native = diagnostic_graph(pair.target, pair.binder, connectivity, geometry)
    if native.edge_index.shape[1] == 0:
        raise ValueError("Native graph has no contacts")
    target_contact = native.edge_index[0].unique()
    binder_contact = native.edge_index[1].unique()
    pivot = pair.target.backbone[target_contact, 1].mean(0)
    receiving = pair.binder.backbone[binder_contact, 1]
    centered = receiving - receiving.mean(0)
    # The interface plane spans the two largest principal directions of the
    # binder contact patch; a compact patch falls back to a fixed tangent basis.
    covariance = centered.T @ centered
    eigval, eigvec = torch.linalg.eigh(covariance)
    u, v = eigvec[:, 2], eigvec[:, 1]
    if eigval[1] < 1e-5:
        normal = (receiving.mean(0) - pivot)
        normal = normal / normal.norm().clamp_min(1e-8)
        guide = torch.eye(3, dtype=pivot.dtype, device=pivot.device)[
            int(torch.argmin(normal.abs()))]
        u = torch.linalg.cross(normal, guide)
        u = u / u.norm().clamp_min(1e-8)
        v = torch.linalg.cross(normal, u)
    normal = torch.linalg.cross(u, v)
    native_degree, native_distance = _stats(native, len(pair.binder.sequence))
    native_mask = native_degree > 0
    n = native.edge_index.shape[1]
    hashed = hashlib.sha256(f"{seed}:{pair.example_id}:v4".encode()).digest()
    phase = int.from_bytes(hashed[:8], "big") / 2**64
    best = None
    for trial in range(attempts):
        theta = 2*math.pi*((trial + phase)/attempts)
        direction = math.cos(theta)*u + math.sin(theta)*v
        magnitude = (2.5, 2.75, 3.0, 3.5)[trial % 4]
        rotation_angle = (0., 5., -5., 10., -10.)[(trial // 4) % 5]*math.pi/180
        angle = torch.tensor(rotation_angle, dtype=pivot.dtype, device=pivot.device)
        rot = _rotate(normal, angle)
        moved = (pair.target.backbone-pivot) @ rot.T + pivot + direction*magnitude
        displacement = moved[target_contact, 1] - pair.target.backbone[target_contact, 1]
        rmsd = float(displacement.square().sum(-1).mean().sqrt())
        if rmsd + 1e-5 < min_interface_rmsd:
            continue
        graph = diagnostic_graph(replace(pair.target, backbone=moved),
                                 pair.binder, connectivity, geometry)
        if graph.edge_index.shape[1] == 0:
            continue
        degree, distance = _stats(graph, len(pair.binder.sequence))
        mask_equal = bool(torch.equal(degree > 0, native_mask))
        edge_error = abs(graph.edge_index.shape[1]-n)/n
        degree_error = float((degree[native_mask]-native_degree[native_mask]).abs().float().mean())
        qs = torch.linspace(0, 1, 11, device=distance.device)
        distance_error = float((torch.quantile(distance, qs) -
                                torch.quantile(native_distance, qs)).abs().max())
        native_sum = torch.zeros((len(pair.binder.sequence), 16), dtype=native.edge_features.dtype)
        decoy_sum = torch.zeros_like(native_sum)
        native_sum.index_add_(0, native.edge_index[1], native.edge_features[:, :16])
        decoy_sum.index_add_(0, graph.edge_index[1], graph.edge_features[:, :16])
        changed = not torch.allclose(native_sum, decoy_sum, atol=1e-5)
        imbalance = (edge_error, degree_error, distance_error)
        if best is None or imbalance < best:
            best = imbalance
        if (mask_equal and changed and edge_error <= max_edge_fraction_error and
                degree_error <= max_mean_interface_receiver_degree_error and
                distance_error <= max_distance_quantile_error):
            audit = dict(example_id=str(pair.example_id), seed=seed, trial=trial,
                         native_edges=n, wrong_pose_edges=graph.edge_index.shape[1],
                         edge_fraction_error=edge_error,
                         mean_interface_receiver_degree_error=degree_error,
                         distance_quantile_error=distance_error,
                         interface_rmsd=rmsd, interface_receiver_mask_equal=True,
                         changed_receiver_features=True,
                         native_interface_receiver_count=int(native_mask.sum()),
                         connectivity=connectivity, geometry=geometry)
            intra = diagnostic_graph(pair.binder, pair.binder,
                                     connectivity, geometry, intra=True)
            return PoseMatchV4(GraphPair(graph, intra), audit)
    raise ValueError(f"No V4 matched wrong pose for {pair.example_id} in {attempts} trials; "
                     f"best imbalance={best}")
