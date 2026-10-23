"""Provenance tests for actual upstream LM-Design/CMLM reference.

No protected holdout, no GPU and no unpublished experimental responses.
"""
from __future__ import annotations
import importlib.util
import unittest
from pathlib import Path
import torch


WORK=Path("/mnt/d/V60_Official_LMDesign_Baseline_20261023")
BYP=Path("/mnt/d/LMDesign_Official_Reference_20261023")


def load_script(name):
    path=WORK/"scripts"/f"{name}.py"
    spec=importlib.util.spec_from_file_location(name,path)
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class OfficialReferenceTests(unittest.TestCase):
    def test_unmodified_upstream_source_checked(self):
        m=load_script("v60_official_lmdesign_gpu")
        status=m.inspect_references(BYP,None,"multichain")
        self.assertTrue(status["original_code_present"])
        self.assertEqual(status["checkpoint_status"],"NOT_DOWNLOADED")
        self.assertFalse(status["original_reproduction_evaluated"])

    def test_reject_different_archive_or_unsupported_dataset(self):
        m=load_script("v60_official_lmdesign_gpu")
        with self.assertRaises(ValueError):
            m.inspect_references(
                BYP,WORK/"external/protein_mpnn_cmlm.zip","multichain")

    def test_official_pretrained_encoder_weights_strict_match(self):
        m=load_script("v60_official_encoder_probe")
        torch.set_num_threads(2)
        enc=m.load_official_encoder()
        self.assertGreater(len(enc.state_dict()),60)
        self.assertFalse(any(p.requires_grad for p in enc.parameters()))

    def test_original_4atom_pdb_encoder_finite(self):
        m=load_script("v60_official_encoder_probe")
        enc=m.load_official_encoder()
        coords,mask,ids,groups,seq=m.parse_pdb(
            BYP/"examples/3uat.pdb")
        self.assertEqual(coords.shape[2:],(4,3))
        self.assertEqual(len(seq),coords.shape[1])
        self.assertEqual(int(torch.unique(groups).numel()),2)
        with torch.inference_mode():
            output=enc(coords,mask,residue_idx=ids,chain_idx=groups)
        self.assertEqual(output["node_feats"].shape[2],128)
        self.assertTrue(torch.isfinite(output["node_feats"]).all())


if __name__=="__main__":
    unittest.main()
