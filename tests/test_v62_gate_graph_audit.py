"""V62 checks on saved matched arms, true hook placement, and integrity."""
import json,torch,unittest
from pathlib import Path
from interface_esm.model import load_small_esm2
from interface_esm.v61_cmlm_fusion import CMLMReferenceFusion,init_tokens,native_loss

ROOT=Path("/mnt/d/V62_FusionGate_CausalAudit_20261024/results")


class V62Tests(unittest.TestCase):
    def test_all_checkpoints_match_architecture_and_cutoff(self):
        meta=json.loads((ROOT/"v62_checkpoint_metadata_manifest.json").read_text())
        self.assertEqual(len(meta),12)
        for item in meta:
            p=ROOT/item["file"]
            check=torch.load(p,map_location="cpu",weights_only=False)
            self.assertEqual(check["metadata"]["after_layer"],item["after_layer"])
            self.assertEqual(check["metadata"]["graph_cutoff_A"],item["graph_cutoff_A"])
            self.assertTrue(item["model_params_unchanged"])

    def test_diagnostic_gate_intervention_changes_predictions(self):
        report=json.loads((ROOT/"v62_gate_diagnostic_seed7.json").read_text())
        sweep=report["iterative_gate_bias_sweep"]
        self.assertGreater(sweep["2.0"]["macro_full_recovery"],
                           sweep["0.0"]["macro_full_recovery"])
        self.assertLess(sweep["6.0"]["macro_full_recovery"],
                        sweep["0.0"]["macro_full_recovery"])
        self.assertFalse(report["model_changed_or_retrained"])

    def test_graph_negative_control_and_neighbor_distribution(self):
        report=json.loads((ROOT/"v62_target_misregistration_seed7.json").read_text())["summary"]
        self.assertEqual(report["any_top1_changed"],0)
        self.assertEqual(report["interface_top1_changed"],0)
        self.assertGreater(report["mean_abs_prob_change"],0)
        topology=json.loads((ROOT/"v62_12A_geometry_manifest.json").read_text())
        d=topology["distribution"]["val"]
        self.assertEqual(d["n_binder_positions"],6409)
        self.assertEqual(d["zero_neighbor"]+d["one_neighbor"]+d["two_plus_neighbors"],6409)
        self.assertEqual(d["two_plus_neighbors"],2196)

    def test_no_graph_specific_advantage_on_paired_runs(self):
        d=json.loads((ROOT/"v62_summary.json").read_text())
        self.assertTrue(d["user_original_final_holdout_untouched"])
        for group in d["groups"]:
            if group["scope"] == "interface":
                self.assertLess(group["macro"]["gatv2"]["refined_recovery"],
                    group["macro"]["mean"]["refined_recovery"])
                continue
            self.assertAlmostEqual(group["macro"]["gatv2"]["refined_recovery"],
                                   group["macro"]["mean"]["refined_recovery"],places=7)

    def test_actual_esm_midlayer_graph_gradients_and_hook_cleanup(self):
        torch.set_num_threads(2)
        source=torch.load("/mnt/d/V56_CURA_Interface_20261023/results/v56_large_esm_cache.pt",
                          map_location="cpu",weights_only=False)
        geometry=torch.load("/mnt/d/V61_CMLM_ESM8M_FullSequence_20261023/results/v61_original_cmlm_embeddings.pt",
                            map_location="cpu",weights_only=False)
        initial=torch.load("/mnt/d/V61_CMLM_ESM8M_FullSequence_20261023/results/v61_original_cmlm_initial_logits.pt",
                           map_location="cpu",weights_only=False)
        row=source["train"][0]
        geom=geometry["split"]["train"][row["example_id"]]
        cmlm=initial["split"]["train"][row["example_id"]]
        pretrained,alpha=load_small_esm2()
        pretrained.eval()
        net=CMLMReferenceFusion(pretrained,mode="cmlm_gatv2").attach_alphabet(alpha)
        net.language.after_layer=3
        checkpoint=torch.load(ROOT/"v62_midlayer_gatv2_seed7.pt",map_location="cpu",weights_only=False)
        missing,unexpected=net.load_state_dict(checkpoint["adapter_and_router"],strict=False)
        self.assertEqual(set(missing),{k for k in net.state_dict() if k.startswith("language.backbone.")})
        self.assertFalse(unexpected)
        before=len(pretrained.layers[2]._forward_hooks)
        result=net(init_tokens(cmlm["sequence"],alpha),row,geom,cmlm["logits_20"])
        self.assertEqual(len(pretrained.layers[2]._forward_hooks),before)
        loss,_=native_loss(result,row["labels"],alpha,anchor=0.005,guard=0.3)
        loss.backward()
        self.assertGreater(float(net.structure.graph.query.weight.grad.abs().sum()),0)
        self.assertGreater(float(net.structure.graph.value.weight.grad.abs().sum()),0)
        self.assertGreater(float(net.confidence_gate[-1].weight.grad.abs().sum()),0)


if __name__=="__main__":
    unittest.main()
