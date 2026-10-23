"""Tests real official ESM2 8M + pretrained MPNN structural features + GATv2."""
import unittest
import torch
from pathlib import Path
from interface_esm.model import load_small_esm2
from interface_esm.graph import InterfaceGraph
from interface_esm.v59_lmdesign_adapter import (
    LMDesignScaledAdapter, LMDesignScaledESM,masked_loss)
from interface_esm.v58_interlayer import RegisteredInterlayerESM
from interface_esm.v58_interlayer import InterlayerRegisteredGraph


class TestLMStyle(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        torch.set_num_threads(2)
        cls.cache=torch.load("/mnt/d/V56_CURA_Interface_20261023/results/v56_large_esm_cache.pt",
                             map_location="cpu",weights_only=False)
        cls.struct=torch.load("/mnt/d/V59_LMDesign_Reference_20261023/results/v59_pretrained_ca_features.pt",
                              map_location="cpu",weights_only=False)
        cls.esm,_=load_small_esm2()
        cls.esm.eval().requires_grad_(False)
        cls.row=cls.cache["val"][0]
        cls.features=cls.struct["split"]["val"][cls.row["example_id"]]
        cls.graph=InterfaceGraph(cls.row["edge_index"],cls.row["edge_features"],
                   cls.row["n_target"],cls.row["n_binder"])

    def tokens(self):
        row=self.row
        ids=row["labels"].clone()
        ids[row["mask"]]=self.esm.mask_idx
        return torch.cat((ids.new_tensor([self.esm.cls_idx]),ids,
                         ids.new_tensor([self.esm.eos_idx])))[None]

    def test_frozen_backbone_identity_then_interior_adapter(self):
        b=self.tokens()
        adapter=LMDesignScaledAdapter(self.esm.embed_dim)
        model=LMDesignScaledESM(self.esm,adapter)
        with torch.no_grad():
            bare=self.esm(b)["logits"]
        hcount=len(self.esm.layers[-1]._forward_hooks)
        out=model(b,self.row["target_h"],self.features["binder_structure"],self.graph)
        self.assertNotEqual(float((bare-out).abs().max()),0.)
        self.assertEqual(len(self.esm.layers[-1]._forward_hooks),hcount)
        loss,_=masked_loss(out,self.row["base_logits"],self.row["labels"],self.row["mask"])
        loss.backward()
        self.assertGreater(float(adapter.cross_attention.q_proj_weight.grad.abs().sum()),0.)
        self.assertGreater(float(adapter.router[0].weight.grad.abs().sum()),0.)
        self.assertGreater(float(adapter.ffn[1].weight.grad.abs().sum()),0.)
        with torch.no_grad():
            restored=self.esm(b)["logits"]
        self.assertTrue(torch.equal(bare,restored))

    def test_gatv2_receives_real_gradients(self):
        b=self.tokens()
        adapter=LMDesignScaledAdapter(self.esm.embed_dim,use_graph=True)
        model=LMDesignScaledESM(self.esm,adapter)
        out=model(b,self.row["target_h"],self.features["binder_structure"],self.graph)
        loss,_=masked_loss(out,self.row["base_logits"],self.row["labels"],self.row["mask"])
        loss.backward()
        self.assertTrue(torch.isfinite(loss))
        self.assertGreater(float(adapter.graph.query.weight.grad.abs().sum()),0.)
        self.assertGreater(float(adapter.graph.gate.grad.abs().sum()),0.)

    def test_pretrained_structure_key_gatv2_is_inside_esm_and_receives_gradients(self):
        """New contribution: GATv2 operates on pretrained MPNN structural keys/values."""
        b=self.tokens()
        adapter=LMDesignScaledAdapter(self.esm.embed_dim,use_graph=True,
                                     graph_position="structure")
        model=LMDesignScaledESM(self.esm,adapter)
        with torch.no_grad():
            baseline=self.esm(b)["logits"]
        old=len(self.esm.layers[-1]._forward_hooks)
        out=model(b,self.row["target_h"],self.features["binder_structure"],
                  self.graph,self.features["target_structure"])
        self.assertEqual(len(self.esm.layers[-1]._forward_hooks),old)
        self.assertGreater(float((out-baseline).abs().max()),0)
        loss,_=masked_loss(out,self.row["base_logits"],self.row["labels"],self.row["mask"])
        loss.backward()
        self.assertTrue(torch.isfinite(loss))
        self.assertGreater(float(adapter.graph.query.weight.grad.abs().sum()),0)
        self.assertGreater(float(adapter.struct_to_hidden.weight.grad.abs().sum()),0)
        self.assertGreater(float(adapter.cross_attention.k_proj_weight.grad.abs().sum()),0)
        self.assertGreater(float(adapter.router[0].weight.grad.abs().sum()),0)
        with torch.no_grad():
            self.assertTrue(torch.equal(baseline,self.esm(b)["logits"]))

    def test_missing_target_structure_rejected_for_structure_gatv2(self):
        adapter=LMDesignScaledAdapter(self.esm.embed_dim,use_graph=True,
                                      graph_position="structure")
        net=LMDesignScaledESM(self.esm,adapter)
        with self.assertRaises(ValueError):
            net(self.tokens(),self.row["target_h"],
                self.features["binder_structure"],self.graph)
    def test_feature_misalignment_fails(self):
        adapter=LMDesignScaledAdapter(self.esm.embed_dim,use_graph=True)
        model=LMDesignScaledESM(self.esm,adapter)
        with self.assertRaises(ValueError):
            model(self.tokens(),self.row["target_h"],
                  self.features["binder_structure"][:-1],self.graph)


if __name__=="__main__":
    unittest.main()
