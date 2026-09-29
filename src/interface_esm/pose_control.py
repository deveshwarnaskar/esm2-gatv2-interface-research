"""Rigid-body wrong-pose control for the zero-target-state geometry channel.

Only the target's observed backbone is transformed. Its sequence and atom mask
are unchanged. Candidate selection uses coordinates and graph statistics, never
binder amino-acid labels or masked-residue losses. Failure to find a sufficiently
matched altered pose is explicit; callers must report exclusions.
"""
from dataclasses import dataclass, replace
import hashlib
import json
import torch
from .diagnostic_model import GraphPair, diagnostic_graph


@dataclass(frozen=True)
class PoseMatch:
    graph: GraphPair
    audit: dict


def _rotation(generator, dtype, device):
    q = torch.randn(4, generator=generator, dtype=dtype)
    q = q / q.norm()
    w, x, y, z = q
    return torch.stack((
        1 - 2*(y*y+z*z), 2*(x*y-z*w), 2*(x*z+y*w),
        2*(x*y+z*w), 1 - 2*(x*x+z*z), 2*(y*z-x*w),
        2*(x*z-y*w), 2*(y*z+x*w), 1 - 2*(x*x+y*y)
    )).reshape(3, 3).to(device)


def _stats(graph, n_binder):
    degrees = torch.bincount(graph.edge_index[1], minlength=n_binder)
    # The first 16 features are RBFs with 0..16 A centers.
    # Recover approximate distances from their center-of-mass for a fixed-bin audit.
    rbf = graph.edge_features[:, :16]
    centers = torch.linspace(0, 16, 16, dtype=rbf.dtype, device=rbf.device)
    distance = (rbf * centers).sum(1) / rbf.sum(1).clamp_min(1e-12)
    return degrees, distance


def matched_wrong_pose(pair, connectivity="8", geometry="ca", *,
                       seed=20260929, attempts=512, max_degree_error=0,
                       max_distance_error=1.0, max_edge_overlap=1.0):
    """Search independently sampled target rigid motions and fail closed.

    Exact receiver degrees and near-matched sorted RBF-derived distances are
    required by default. The returned audit records actual edge overlap, degree
    error and distance error; these bounds must be fixed before fitting.
    """
    pair.target.validate()
    pair.binder.validate()
    if attempts < 1 or max_degree_error < 0 or max_distance_error < 0:
        raise ValueError("Invalid search budget or matching tolerance")
    if not 0 <= max_edge_overlap <= 1:
        raise ValueError("Invalid native-overlap bound")
    native = diagnostic_graph(pair.target, pair.binder, connectivity, geometry)
    if native.edge_index.shape[1] == 0:
        raise ValueError("Native graph has no eligible contacts")
    native_degree, native_distance = _stats(native, len(pair.binder.sequence))
    observed = pair.target.atom_mask[:, 1]
    center = pair.target.backbone[observed, 1].mean(0)
    if not torch.isfinite(center).all():
        raise ValueError("No observed CA centroid")
    identifier = str(pair.example_id)
    digest = hashlib.sha256(json.dumps([seed, identifier]).encode()).digest()
    generator = torch.Generator().manual_seed(int.from_bytes(digest[:8], "big"))
    native_edges = set(map(tuple, native.edge_index.T.tolist()))
    n = native.edge_index.shape[1]
    for trial in range(attempts):
        rotation = _rotation(generator, pair.target.backbone.dtype, center.device)
        # Keep the target near the bound interface; test independent translations
        # rather than selecting transformations by model score or amino-acid labels.
        jitter = torch.randn(3, generator=generator, dtype=center.dtype).to(center.device) * 2.0
        moved = (pair.target.backbone - center) @ rotation.T + center + jitter
        target = replace(pair.target, backbone=moved)
        graph = diagnostic_graph(target, pair.binder, connectivity, geometry)
        if graph.edge_index.shape[1] != n:
            continue
        degrees, distances = _stats(graph, len(pair.binder.sequence))
        degree_error = int((degrees - native_degree).abs().max())
        distance_error = float((distances.sort().values -
                                native_distance.sort().values).abs().max())
        overlap = len(native_edges & set(map(tuple, graph.edge_index.T.tolist()))) / n
        # Source labels are invisible when target states are zero. Require a
        # changed geometry feature multiset at a receiving binder residue.
        def receiver_features(g):
            return [g.edge_features[g.edge_index[1] == i].sort(dim=0).values
                    for i in range(g.n_binder)]
        changed = any(not torch.allclose(a, b, atol=1e-5)
                      for a, b in zip(receiver_features(native), receiver_features(graph))
                      if a.shape == b.shape)
        if (degree_error <= max_degree_error and
                distance_error <= max_distance_error and
                overlap <= max_edge_overlap and changed):
            audit = dict(example_id=identifier, seed=seed, trial=trial,
                         edges=n, max_receiver_degree_error=degree_error,
                         max_sorted_distance_error=distance_error,
                         native_edge_overlap=overlap,
                         receiver_geometry_changed=True,
                         target_observed_ca=int(observed.sum()),
                         binder_observed_ca=int(pair.binder.atom_mask[:, 1].sum()),
                         geometry=geometry, connectivity=connectivity)
            return PoseMatch(GraphPair(graph,
                diagnostic_graph(pair.binder, pair.binder, connectivity, geometry, intra=True)), audit)
    raise ValueError(f"No matched wrong pose for {identifier} in {attempts} trials")
