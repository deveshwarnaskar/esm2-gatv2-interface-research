"""Deterministic CURA architecture checks; synthetic data only."""
import unittest
import torch
from interface_esm.graph import InterfaceGraph
from interface_esm.cura_interface import CURAInterface, counterfactual_registration, loss_terms


class CURATests(unittest.TestCase):
    def setUp(self):
        torch.manual_seed(4)
        self.graph = InterfaceGraph(
            torch.tensor([[0, 1, 2, 3, 4, 5], [0, 0, 1, 1, 2, 2]]),
            torch.randn(6, 31), 7, 3)

    def test_counterfactual_keeps_edges_degrees_features(self):
        cf = counterfactual_registration(self.graph, 2)
        self.assertEqual(cf.edge_index.shape, self.graph.edge_index.shape)
        self.assertTrue(torch.equal(cf.edge_index[1], self.graph.edge_index[1]))
        self.assertTrue(torch.equal(cf.edge_features, self.graph.edge_features))
        self.assertFalse(torch.equal(cf.edge_index[0], self.graph.edge_index[0]))
        self.assertTrue(torch.equal(
            torch.bincount(cf.edge_index[1], minlength=3),
            torch.bincount(self.graph.edge_index[1], minlength=3)))

    def test_both_gatv2_and_router_receive_finite_gradients(self):
        model = CURAInterface(12, 25)
        h_binder = torch.randn(3, 12)
        h_target = torch.randn(7, 12)
        logits = torch.randn(3, 25)
        out = model(h_binder, h_target, logits, self.graph, shift=2)
        loss, terms = loss_terms(out, logits, torch.tensor([3, 8, 12]),
                                 torch.tensor([True, True, False]))
        self.assertTrue(torch.isfinite(loss))
        loss.backward()
        self.assertGreater(float(model.graph.query.weight.grad.abs().sum()), 0)
        self.assertGreater(float(model.router[0].weight.grad.abs().sum()), 0)
        self.assertGreater(float(model.residual_logits.weight.grad.abs().sum()), 0)
        self.assertTrue(all(p.grad is None or torch.isfinite(p.grad).all()
                            for p in model.parameters()))

    def test_counterfactual_is_deterministic(self):
        a = counterfactual_registration(self.graph, 2)
        b = counterfactual_registration(self.graph, 2)
        self.assertTrue(torch.equal(a.edge_index, b.edge_index))
        with self.assertRaises(ValueError):
            counterfactual_registration(self.graph, 0)


if __name__ == "__main__":
    unittest.main()
