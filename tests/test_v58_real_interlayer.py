"""Prove that official ESM-2 *later layers* see the GATv2 update.

This test is not an experimental protein-binding or design validation.
"""
from __future__ import annotations
import unittest
import torch
from interface_esm.model import load_small_esm2
from interface_esm.v58_interlayer import InterlayerRegisteredGraph, RegisteredInterlayerESM
from interface_esm.oriented_graph import build_oriented_interface_graph


def synthetic_backbone(n, *, dx=0., dy=0.):
    # Synthetic geometric frames with distinct N/CA/C; no biological meaning.
    base = torch.arange(n, dtype=torch.float32) * 3.8 + dx
    ca = torch.stack((base, torch.full_like(base, dy), torch.zeros_like(base)), -1)
    n_atom = ca + torch.tensor([-.4, .7, .7])
    c_atom = ca + torch.tensor([.5, -.7, .7])
    return torch.stack((n_atom, ca, c_atom), 1)


class TestInterlayer(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        torch.manual_seed(58)
        torch.set_num_threads(2)
        cls.esm, cls.abc = load_small_esm2()
        cls.esm.requires_grad_(False).eval()
        cls.converter = cls.abc.get_batch_converter()

    def tokens(self):
        _, _, b = self.converter([("binder", "ACDEFGHIK")])
        _, _, t = self.converter([("target", "LMNPQRSTV")])
        b[0, 4] = self.abc.mask_idx
        with torch.no_grad():
            target = self.esm(t, repr_layers=[3])["representations"][3][0, 1:-1]
        return b, target

    def test_hook_is_inside_esm_and_updates_afterward(self):
        b, target = self.tokens()
        g = build_oriented_interface_graph(synthetic_backbone(9,dy=0.0),
                                           synthetic_backbone(9,dy=5.0))
        adapter = InterlayerRegisteredGraph(self.esm.embed_dim)
        net = RegisteredInterlayerESM(self.esm, adapter, after_layer=3)
        with torch.no_grad():
            plain = self.esm(b)["logits"]
        old_hooks = len(self.esm.layers[2]._forward_hooks)
        conditioned = net(b, target, g)
        self.assertEqual(len(self.esm.layers[2]._forward_hooks), old_hooks)
        self.assertEqual(conditioned.shape, plain.shape)
        self.assertGreater(float((conditioned-plain).abs().max()), 1e-8)
        loss = torch.nn.functional.cross_entropy(conditioned[0, 4:5],
                                                  torch.tensor([self.abc.get_idx("E")]))
        loss.backward()
        self.assertGreater(float(adapter.graph.gate.grad.abs().sum()), 0)
        self.assertGreater(float(adapter.graph.query.weight.grad.abs().sum()), 0)
        self.assertGreater(float(adapter.router[0].weight.grad.abs().sum()), 0)
        with torch.no_grad():
            restored = self.esm(b)["logits"]
        self.assertTrue(torch.equal(plain, restored))

    def test_empty_graph_is_exact_fallback(self):
        b, target = self.tokens()
        g = build_oriented_interface_graph(synthetic_backbone(9,dy=0),
                                           synthetic_backbone(9,dy=100))
        self.assertEqual(g.edge_features.shape[0], 0)
        net = RegisteredInterlayerESM(self.esm,
             InterlayerRegisteredGraph(self.esm.embed_dim), after_layer=3)
        with torch.no_grad():
            plain = self.esm(b)["logits"]
            conditioned = net(b, target, g)
        self.assertTrue(torch.equal(plain, conditioned))

    def test_graph_wrong_target_length_rejected(self):
        b, target = self.tokens()
        g = build_oriented_interface_graph(synthetic_backbone(9),
                                           synthetic_backbone(9,dy=5))
        net = RegisteredInterlayerESM(self.esm,
             InterlayerRegisteredGraph(self.esm.embed_dim), after_layer=3)
        with self.assertRaises(ValueError):
            net(b, target[:-1], g)


if __name__ == "__main__":
    unittest.main()
