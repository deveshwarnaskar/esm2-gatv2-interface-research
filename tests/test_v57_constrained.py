"""V57 tests are synthetic software checks, not biological validation."""
import unittest
import torch
from interface_esm.graph import InterfaceGraph
from interface_esm.v57_constrained import ConstrainedInterfaceHead, constrained_loss


class ConstrainedHeadTests(unittest.TestCase):
    def setUp(self):
        torch.manual_seed(57)
        self.hb = torch.randn(5, 16)
        self.ht = torch.randn(7, 16)
        self.logits = torch.randn(5, 25)
        self.labels = torch.tensor([1, 2, 3, 4, 5])
        self.mask = torch.tensor([True, False, True, True, False])
        self.g = InterfaceGraph(
            torch.tensor([[0, 1, 2, 3, 4, 5, 6], [0, 0, 1, 2, 2, 3, 4]]),
            torch.randn(7, 31), 7, 5)

    def test_cap_and_gradient_for_gatv2_and_mean(self):
        for attention in ("gatv2", "mean"):
            model = ConstrainedInterfaceHead(16, 25, attention=attention,
                                             max_logit_shift=0.15)
            out = model(self.hb, self.ht, self.logits, self.g)
            self.assertLessEqual(float(out["correction"].abs().max()), 0.15)
            self.assertGreater(float(out["correction"].abs().sum()), 0.0)
            self.assertTrue(torch.allclose(out["fused"] - out["correction"], self.logits))
            loss, _ = constrained_loss(out, self.logits, self.labels, self.mask)
            loss.backward()
            self.assertTrue(torch.isfinite(loss))
            self.assertGreater(float(model.residual_logits.weight.grad.abs().sum()), 0.0)
            self.assertGreater(float(model.router[0].weight.grad.abs().sum()), 0.0)
            self.assertGreater(float(model.graph.gate.grad.abs().sum()), 0.0)

    def test_missing_contacts_fallback_exact_baseline(self):
        graph = InterfaceGraph(torch.empty(2, 0, dtype=torch.long),
                               torch.empty(0, 31), 7, 5)
        model = ConstrainedInterfaceHead(16, 25)
        out = model(self.hb, self.ht, self.logits, graph)
        self.assertTrue(torch.equal(out["fused"], self.logits))
        self.assertTrue(torch.equal(out["correction"], torch.zeros_like(self.logits)))

    def test_invalid_cap_and_mask(self):
        with self.assertRaises(ValueError):
            ConstrainedInterfaceHead(16, 25, max_logit_shift=0)
        model = ConstrainedInterfaceHead(16, 25)
        out = model(self.hb, self.ht, self.logits, self.g)
        with self.assertRaises(ValueError):
            constrained_loss(out, self.logits, self.labels, torch.zeros(5, dtype=torch.bool))


if __name__ == "__main__":
    unittest.main()

