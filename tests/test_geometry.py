"""PURPOSE: Verify oriented geometry, missing atoms and unchanged zero-gate behavior.
BIOLOGICAL MEANING: Rotating a whole complex cannot change residue predictions.
INPUT: Synthetic right-handed backbones and random miniature ESM-2 weights.
OUTPUT: Assertions; these are software checks, not evidence of useful learning.
SHAPES: atoms [L,3,3], features [E,33], logits [1,L+2,V].
MATH: F'^T u'=F^T u under common SO(3) transforms; tanh(0)=0.
PREREQUISITES: torch.testing, rigid transforms, orthogonal matrices, masks.
SOURCES: https://github.com/dauparas/ProteinMPNN ; https://github.com/facebookresearch/esm
"""
from dataclasses import replace
import torch
from esm.model.esm2 import ESM2
from interface_esm.data.alignment import AlignedChain
from interface_esm.graph import build_interface_graph
from interface_esm.geometry import local_frames, with_local_frames
from interface_esm.adapter import CrossInterfaceAdapter
from interface_esm.model import InterfaceESM


def test_frames_invariance_missing_atoms_and_model():
    torch.manual_seed(12)
    torch.set_num_threads(1)
    xyz = torch.randn(5, 3, 3)
    target = AlignedChain('ACDEF', tuple((i, '') for i in range(5)), xyz,
                          torch.ones(5, 3, dtype=torch.bool))
    binder = replace(target, backbone=xyz+torch.tensor([2., 1., 0.]))
    ca = build_interface_graph(target.backbone[:, 1], binder.backbone[:, 1])
    graph = with_local_frames(ca, target, binder)
    q, _ = torch.linalg.qr(torch.randn(3, 3))
    if torch.linalg.det(q) < 0:
        q[:, 0] *= -1
    moved = [replace(c, backbone=c.backbone@q+10) for c in (target, binder)]
    other = with_local_frames(build_interface_graph(moved[0].backbone[:, 1],
                              moved[1].backbone[:, 1]), *moved)
    torch.testing.assert_close(graph.edge_features, other.edge_features, atol=3e-6, rtol=3e-5)
    frame, valid = local_frames(target)
    torch.testing.assert_close(frame.transpose(-1, -2)@frame, torch.eye(3).expand(5, 3, 3), atol=1e-6, rtol=1e-5)
    missing = target.atom_mask.clone(); missing[0, 0] = False
    f, v = local_frames(replace(target, atom_mask=missing))
    assert not v[0] and torch.count_nonzero(f[0]) == 0
    degenerate = replace(target, backbone=torch.zeros_like(xyz))
    assert not local_frames(degenerate)[1].any()
    backbone = ESM2(num_layers=3, embed_dim=32, attention_heads=4).eval()
    model = InterfaceESM(backbone, CrossInterfaceAdapter(32, edge_dim=33), 1).eval()
    tokens = backbone.alphabet.get_batch_converter()([('b', 'ACDEF')])[2]
    target_tokens = tokens.clone()
    tokens[:, 2] = backbone.alphabet.mask_idx
    with torch.no_grad():
        base = backbone(tokens)['logits']
        torch.testing.assert_close(model(tokens, target_tokens, graph), base, atol=0, rtol=0)
        model.adapter.gate.fill_(.5)
        torch.testing.assert_close(model(tokens, target_tokens, graph), model(tokens, target_tokens, other), atol=1e-5, rtol=1e-5)
        assert not torch.allclose(model(tokens, target_tokens, graph), base)
