"""Cache original-pretrained ByProt ProteinMPNN-CMLM structure embeddings.

Uses authentic unaltered upstream encoder and its strict-loaded original
Zenodo best.ckpt, with REAL four-atom PINDER structures aligned to source.
No reliance on experimental mutation measurements or GPU.
"""
from __future__ import annotations
import argparse, hashlib, importlib.util, json, sys, time
from pathlib import Path
import torch


V60=Path("/mnt/d/V60_Official_LMDesign_Baseline_20261023/scripts")
sys.path.insert(0,str(V60))
from v60_official_encoder_probe import load_official_encoder, CHECKPOINT


def run(args):
    torch.set_num_threads(2)
    if args.out.exists():
        raise FileExistsError("Refusing to overwrite pretrained source cache")
    structural=torch.load(args.four_atom_cache,map_location="cpu",weights_only=False)
    esm=torch.load(args.esm_cache,map_location="cpu",weights_only=False)
    if structural["source_manifest_sha256"]!=esm["manifest_sha256"]:
        raise ValueError("4-atom structures and ESM source manifest must match")
    model=load_official_encoder()
    weights_sha=hashlib.sha256(CHECKPOINT.read_bytes()).hexdigest()
    result={
        "source_manifest_sha256":esm["manifest_sha256"],
        "original_cmlm_checkpoint_sha256":weights_sha,
        "unmodified_upstream_encoder":True,
        "atoms":["N","CA","C","O"],
        "no_imputed_oxygen":True,
        "split":{"train":{},"val":{}}
    }
    t=time.monotonic()
    for split in ("train","val"):
        for index,ex in enumerate(esm[split],1):
            id_=ex["example_id"]
            source=structural["split"][split][id_]
            x=torch.cat((source["target_coords"],source["binder_coords"]),0)[None]
            nt=int(ex["n_target"]);nb=int(ex["n_binder"])
            if x.shape!=(1,nt+nb,4,3):
                raise AssertionError("Original CMLM input shape alignment differs from ESM source")
            mask=torch.ones((1,nt+nb))
            residue_idx=torch.cat((torch.arange(nt),
                                   torch.arange(nb)+nt+100))[None]
            chain_idx=torch.cat((torch.ones(nt),
                                 torch.full((nb,),2)))[None]
            with torch.inference_mode():
                output=model(x,mask,residue_idx=residue_idx,chain_idx=chain_idx)
            feats=output["node_feats"][0].contiguous()
            result["split"][split][id_]={
                "target_structure":feats[:nt].detach().clone(),
                "binder_structure":feats[nt:].detach().clone(),
            }
            if index%60==0:
                print(json.dumps({"split":split,"done":index,"total":len(esm[split]),
                                  "seconds":round(time.monotonic()-t,1)}),flush=True)
    args.out.parent.mkdir(parents=True,exist_ok=True)
    torch.save(result,args.out)
    print(json.dumps({"complete":True,"train":len(result["split"]["train"]),
                      "development":len(result["split"]["val"]),
                      "seconds":round(time.monotonic()-t,2),
                      "weights_sha256":weights_sha,
                      "out":str(args.out)}),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--four-atom-cache",type=Path,required=True)
    p.add_argument("--esm-cache",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    run(p.parse_args())
