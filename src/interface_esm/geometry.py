"""PURPOSE: Add optional invariant N/CA/C frame features without changing the core.
BIOLOGICAL MEANING: Backbone orientation distinguishes poses with equal CA distances.
INPUT: Aligned target/binder chains, and the reference CA InterfaceGraph.
OUTPUT: The same edges with 33 instead of 16 features; absent frames are masked.
SHAPES: atoms [L,3,3] ordered N,CA,C; frames [L,3,3] with basis columns;
edge attributes [E,33] = RBF16 + directions3+3 + rotation9 + validity2.
MATH: e1=unit(C-CA), e2=unit((N-CA)-dot(N-CA,e1)e1), e3=e1 cross e2.
For target-to-binder unit displacement u, append Ft^T u, Fb^T(-u), Ft^T Fb.
Under a shared proper rotation Q, (QFt)^T(Qu)=Ft^T u. Translation cancels.
PREREQUISITES: Gram-Schmidt, dot/cross products, rotation matrices, atom masks.
SOURCES: Established geometric features, not a novelty claim. ProteinMPNN:
https://github.com/dauparas/ProteinMPNN/blob/main/protein_mpnn_utils.py
Invariant point attention: https://doi.org/10.1038/s41586-021-03819-2
"""
import torch
from .graph import InterfaceGraph


def local_frames(chain, eps=1e-6):
    """Return right-handed frames and validity; missing/collinear atoms give zeros."""
    chain.validate()
    n, ca, c = chain.backbone.unbind(dim=1)
    x = c-ca
    nx = x.norm(dim=-1, keepdim=True)
    e1 = x/nx.clamp_min(eps)
    y = n-ca
    y = y-(y*e1).sum(-1, keepdim=True)*e1
    ny = y.norm(dim=-1, keepdim=True)
    e2 = y/ny.clamp_min(eps)
    valid = chain.atom_mask.all(-1) & (nx[:, 0] > eps) & (ny[:, 0] > eps)
    frames = torch.stack((e1, e2, torch.linalg.cross(e1, e2)), dim=-1)
    return torch.where(valid[:, None, None], frames, torch.zeros_like(frames)), valid


def with_local_frames(graph, target, binder):
    """Keep CA contacts and native mask eligibility identical in geometry ablations."""
    graph.validate()
    ft, vt = local_frames(target)
    fb, vb = local_frames(binder)
    src, dst = graph.edge_index
    d = binder.backbone[dst, 1]-target.backbone[src, 1]
    u = d/d.norm(dim=-1, keepdim=True).clamp_min(1e-6)
    left, right = ft[src], fb[dst]
    dt = torch.einsum('eji,ej->ei', left, u)
    db = torch.einsum('eji,ej->ei', right, -u)
    relative = left.transpose(-1, -2) @ right
    valid = torch.stack((vt[src], vb[dst]), -1).to(d.dtype)
    features = torch.cat((graph.edge_features, dt, db, relative.flatten(1), valid), -1)
    result = InterfaceGraph(graph.edge_index, features, graph.n_target, graph.n_binder)
    result.validate()
    return result
