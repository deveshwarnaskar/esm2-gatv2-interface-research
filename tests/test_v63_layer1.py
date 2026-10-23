"""Layer-1 actual ESM-2 hook test, training gradients and exact rollback."""
import json
import unittest
from pathlib import Path
import torch
from interface_esm.model import load_small_esm2
from interface_esm.v61_cmlm_fusion import (
    CMLMReferenceFusion,init_tokens,native_loss)

ROOT=Path("/mnt/d/V63_Layer1_GATv2_20261024/results")


class Layer1Tests(unittest.TestCase):
    def test_fitted_layer_1_real_forward_gradients_and_restoration(self):
        torch.set_num_threads(2)
        cache=torch.load("/mnt/d/V56_CURA_Interface_20261023/results/v56_large_esm_cache.pt",
                         map_location="cpu",weights_only=False)
        features=torch.load("/mnt/d/V61_CMLM_ESM8M_FullSequence_20261023/results/v61_original_cmlm_embeddings.pt",
                            map_location="cpu",weights_only=False)
        starts=torch.load("/mnt/d/V61_CMLM_ESM8M_FullSequence_20261023/results/v61_original_cmlm_initial_logits.pt",
                          map_location="cpu",weights_only=False)
        row=cache["train"][0]
        f=features["split"]["train"][row["example_id"]]
        c=starts["split"]["train"][row["example_id"]]
        model,alphabet=load_small_esm2()
        x=init_tokens(c["sequence"],alphabet)
        with torch.no_grad():
            original=model(x)["logits"]
        layer1_hooks_before=len(model.layers[0]._forward_hooks)
        layer3_hooks_before=len(model.layers[2]._forward_hooks)
        adapter=CMLMReferenceFusion(model,mode="cmlm_gatv2").attach_alphabet(alphabet)
        checkpoint=torch.load(ROOT/"v63_layer1_gatv2_seed7.pt",
                              map_location="cpu",weights_only=False)
        self.assertEqual(checkpoint["metadata"]["after_layer"],1)
        missing,unexpected=adapter.load_state_dict(checkpoint["adapter_and_router"],strict=False)
        self.assertFalse(unexpected)
        self.assertEqual(set(missing),
                         {k for k in adapter.state_dict()
                          if k.startswith("language.backbone.")})
        adapter.language.after_layer=1
        out=adapter(x,row,f,c["logits_20"])
        self.assertEqual(len(model.layers[0]._forward_hooks),layer1_hooks_before)
        self.assertEqual(len(model.layers[2]._forward_hooks),layer3_hooks_before)
        loss,_=native_loss(out,row["labels"],alphabet)
        loss.backward()
        self.assertGreater(float(adapter.structure.graph.query.weight.grad.abs().sum()),0)
        self.assertGreater(float(adapter.structure.graph.value.weight.grad.abs().sum()),0)
        self.assertGreater(float(adapter.confidence_gate[-1].weight.grad.abs().sum()),0)
        with torch.no_grad():
            recovered=model(x)["logits"]
        self.assertTrue(torch.equal(original,recovered))

    def test_six_trained_runs_same_source(self):
        summary=json.loads((ROOT/"v63_layer1_vs3_summary.json").read_text())
        self.assertEqual(summary["train_complexes"],222)
        self.assertEqual(summary["dev_complexes"],62)
        self.assertEqual(summary["layers_compared"],[1,3])
        self.assertEqual(summary["seeds"],[7,11])
        self.assertFalse(summary["independent_test_or_original_final_holdout_used"])
        for arm in ("gatv2","mean","only"):
            for seed in (7,11):
                p=ROOT/f"v63_layer1_{arm}_seed{seed}.pt"
                d=torch.load(p,map_location="cpu",weights_only=False)
                self.assertEqual(d["metadata"]["after_layer"],1)
                self.assertEqual(d["metadata"]["arm"],f"cmlm_{arm}")

    def test_graph_not_better_than_mean_on_development(self):
        d=json.loads((ROOT/"v63_layer1_vs3_summary.json").read_text())
        gat=d["macro_metrics"]["layer1_gatv2"]
        mean=d["macro_metrics"]["layer1_mean"]
        self.assertLess(gat["refined_recovery"],mean["refined_recovery"])

    def test_inference_path_reports_layer_one(self):
        d=json.loads((ROOT/"v63_inference_layer1_smoke.json").read_text())
        self.assertEqual(d["injection_after_transformer_layer"],1)
        self.assertEqual(d["contact_graph_cutoff_A"],8)
        self.assertTrue(d["proposed_complete_binder_sequence"])
        self.assertEqual(len(d["proposed_complete_binder_sequence"]),14)


if __name__=="__main__":
    unittest.main()
