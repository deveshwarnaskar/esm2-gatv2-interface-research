"""V61 unit checks: full-sequence masking, no native leakage, exact baselines."""
import unittest
import torch
import esm
from pathlib import Path
from interface_esm.v61_cmlm_fusion import (CANONICAL,CMLM_ORDER,
    esm_input,refine_sequence,native_loss)
from interface_esm.v61_full_sequence import training_mask


class FakeFusion:
    def __init__(self):
        self.calls=0
    def __call__(self,tokens,row,structural,cmlm_logits):
        self.calls+=1
        n=int(row["labels"].numel())
        prob=torch.ones(n,len(CANONICAL))/len(CANONICAL)
        # One confident residue; remainder uniform, should remask skeptical sites.
        prob[:,0]=0.5
        prob[:,1:]=(0.5/(len(CANONICAL)-1))
        return {"probs":prob,"gate":torch.zeros(n)}


class V61FullSequenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.alpha=esm.Alphabet.from_architecture("ESM-1b")
        cls.labels=torch.tensor([cls.alpha.get_idx(x) for x in "ACDEFGHIKLMNPQRSTVWY"])

    def test_alphabet_mapping_exact(self):
        self.assertEqual(set(CMLM_ORDER),set(CANONICAL))
        self.assertEqual(len(CANONICAL),20)
        self.assertEqual(len(CMLM_ORDER),20)

    def test_training_masks_whole_protein(self):
        all_masks=[]
        for idx in range(3):
            tokens,mask=training_mask(self.labels,self.alpha,seed=7,index=idx,epoch=0)
            self.assertEqual(tokens.shape,(1,len(self.labels)+2))
            self.assertEqual(int(mask.sum()),int((tokens[0,1:-1]==self.alpha.mask_idx).sum()))
            all_masks.append(int(mask.sum()))
        self.assertEqual(all_masks[0],20)
        self.assertGreater(all_masks[1],0)
        self.assertGreater(all_masks[2],0)

    def test_proposal_does_not_read_native_binder_sequence(self):
        fusion=FakeFusion()
        ref="C"*len(self.labels)
        cmlm={"sequence":ref,"logits_20":torch.randn(len(ref),20)}
        row={"labels":self.labels.clone()}
        alternative={"labels":torch.roll(self.labels,5)}
        out_a=refine_sequence(fusion,self.alpha,row,{},cmlm,iterations=5)
        out_b=refine_sequence(fusion,self.alpha,alternative,{},cmlm,iterations=5)
        self.assertEqual(out_a["sequence"],out_b["sequence"])
        self.assertEqual(len(out_a["sequence"]),len(ref))
        self.assertEqual(out_a["steps"] if "steps" in out_a else len(out_a["iterations"]),5)
        self.assertEqual(out_a["iterations"][-1]["remasked_for_next_iteration"],0)
        self.assertEqual(fusion.calls,10)

    def test_prior_can_be_left_unchanged(self):
        seq="ACDEFG"
        ids=esm_input(seq,self.alpha)
        self.assertEqual(ids.shape,(1,len(seq)+2))
        self.assertEqual(ids[0,0].item(),self.alpha.cls_idx)
        self.assertEqual(ids[0,-1].item(),self.alpha.eos_idx)
        with self.assertRaises(ValueError):
            esm_input("ABX",self.alpha)

    def test_original_cmlm_checkpoint_and_paired_seed_artifacts(self):
        root=Path("/mnt/d/V61_CMLM_ESM8M_FullSequence_20261023/results")
        for arm in ("cmlm_only","cmlm_gatv2","cmlm_mean"):
            for seed in (7,11,23):
                p=root/f"v61_anchored_{arm}_seed{seed}.pt"
                self.assertTrue(p.exists(),str(p))
                weights=torch.load(p,map_location="cpu",weights_only=False)
                self.assertEqual(weights["metadata"]["arm"],arm)
                self.assertTrue(weights["checkpoint_is_trimmed_verified"])
                self.assertGreater(len(weights["adapter_and_router"]),10)
                self.assertFalse(any(k.startswith("language.backbone.") for k in weights["adapter_and_router"]))


if __name__=="__main__":
    unittest.main()
