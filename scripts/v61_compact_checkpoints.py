"""Repack V61 trained models without redistributing frozen ESM weights.

This keeps every learned CMLM-GATv2/mean/adapter/gating tensor and stores
the ESM-2 backbone name, source cohort digest and original CMLM digest.
Validates all trained checkpoint keys before atomic replacement.
"""
import argparse,torch
from pathlib import Path


def main(root):
    for p in sorted(root.glob("v61_anchored_*_seed*.pt")):
        obj=torch.load(p,map_location="cpu",weights_only=False)
        full=obj["model"]
        keep={k:v for k,v in full.items() if not k.startswith("language.backbone.")}
        removed=[k for k in full if k.startswith("language.backbone.")]
        if not removed or not keep:
            raise ValueError(f"{p} is missing either ESM or learned adapter parameters")
        compact={"adapter_and_router":keep,
                 "metadata":obj["metadata"],
                 "frozen_esm_weights_required_separately":True,
                 "frozen_pretrained_cmlm_weights_required_separately":True,
                 "checkpoint_is_trimmed_verified":True}
        tmp=p.with_suffix(".new")
        torch.save(compact,tmp)
        check=torch.load(tmp,map_location="cpu",weights_only=False)
        if set(check["adapter_and_router"])!=set(keep):
            raise AssertionError("Lost learned parameters")
        if check["metadata"]!=obj["metadata"]:
            raise AssertionError("Metadata changed")
        tmp.replace(p)
        print(p.name,len(removed),"frozen-ESM keys omitted",
              len(keep),"trained keys stored",p.stat().st_size,"bytes",flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path,required=True)
    args=p.parse_args()
    main(args.root)
