#!/usr/bin/env python3
"""Faithful official METALIC checkpoint forward path, adapted only to evaluation split:
- official instadeepai/metalic Python class and released pretrained weights;
- exact JUN construct, 12 target anchors, 282 disjoint evaluation variants;
- no fine-tuning (in-context-only version), source-only label normalization;
- precompute/caches invariant ESM-2 embeddings (no model architecture changes).
This is not the full published fine-tuned Metalic result; checkpoint/task port.
"""
from __future__ import annotations
import argparse, json, os, sys, csv, hashlib, gc, time
from pathlib import Path
import numpy as np
import torch

ROOT=Path("/mnt/d/RA_SACT_ExternalBenchmark_20261021")
COMP=ROOT/"comparison"
MROOT=ROOT/"external_official/metalic"
sys.path.insert(0,str(MROOT))
sys.path.insert(0,str(COMP))
from compare_v49_jun import public_loader,DATA_SHA,PARTNER_SHA,hash_file,bootstrap_diff
from omegaconf import OmegaConf

def main():
 ap=argparse.ArgumentParser()
 ap.add_argument("--smoke",action="store_true")
 ap.add_argument("--chunk",type=int,default=8)
 ap.add_argument("--out",type=Path,default=COMP/"metalic_official_icl")
 args=ap.parse_args()
 torch.set_num_threads(3)
 np.random.seed(20261021);torch.manual_seed(20261021)
 args.out.mkdir(parents=True,exist_ok=True)
 os.environ["HF_HOME"]=str(ROOT/"hf_model_cache")
 os.environ["TORCH_HOME"]=str(ROOT/"torch_model_cache")
 os.environ["HF_HUB_DISABLE_TELEMETRY"]="1"
 os.environ["TOKENIZERS_PARALLELISM"]="false"
 from meta.dataclasses import Candidate
 from meta.models.metasurrogate import ProteinNPTMetaSurrogate
 model_cfg=OmegaConf.load(MROOT/"config/surrogate/metanpt.yaml")
 cfg=model_cfg
 cfg.train_config.num_finetune_at_eval=0
 cfg.train_config.query_size=args.chunk
 cfg.train_config.default_query_sz=args.chunk
 cfg.train_config.eval_chunk_strategy="chunk"
 ckpt=MROOT/"checkpoint_seed_46.pt"
 ck_sha=hash_file(ckpt)
 print("OFFICIAL_CHECKPOINT_SHA256",ck_sha,flush=True)
 print("IMPORT_OK",flush=True)
 t0=time.time()
 model=ProteinNPTMetaSurrogate(name=cfg.name,model_config=cfg.model_config,train_config=cfg.train_config)
 sd=torch.load(ckpt,weights_only=True,map_location="cpu",mmap=True)["model"]
 loaded=model.load_state_dict(sd,strict=True)
 del sd
 print("MODEL_LOADED_STRICT",loaded,"elapsed",round(time.time()-t0,2),flush=True)
 model.eval()
 path=ROOT/"public_inputs/jun_data3.xlsx"
 partner_table=ROOT/"source_v49/audit_sources/v49/jun_partners.tsv"
 assert hash_file(path)==DATA_SHA and hash_file(partner_table)==PARTNER_SHA
 seqs,wt,targets,keys,yy,nall=public_loader(ROOT/"source_v49")(path,partner_table)
 assert len(wt)==62 and len(keys)==294 and yy.shape==(294,52)
 muts=[Candidate(wt[:pos-1]+mut+wt[pos:]) for pos,w,mut in keys]
 assert all(len(c.sequence)==62 for c in muts)
 cache=args.out/"mutant_embeddings.npy"
 if cache.exists():
  em=np.load(cache)
 else:
  tensors=[]
  with torch.inference_mode():
   for st in range(0,len(muts),16):
    z=model.embed(muts[st:st+16]).float().detach().cpu()
    tensors.append(z.numpy())
    if st%64==0: print("EMBEDDED",st+len(z),"/",len(muts),flush=True)
  em=np.concatenate(tensors,axis=0)
  np.save(cache,em)
  del tensors
 assert em.shape[0]==294
 print("EMBED_SHAPE",em.shape,flush=True)
 Y=yy.T.astype(np.float64)
 frozen=json.loads((COMP/"jun_frozen_5000.json").read_text())
 sys.path.insert(0,str(ROOT/"source_v49/src"))
 from v49_ra_sact_reference import spearman
 old=(args.out/"result_partial.json")
 done=json.loads(old.read_text()) if old.exists() else {"contexts":{}}
 for i,target in enumerate(targets):
  if args.smoke and i>0:break
  if target in done["contexts"]:continue
  fold=str(i%6)
  anchors=np.array(frozen["folds"][fold]["anchors"],dtype=int)
  eval_idx=np.array([j for j in range(294) if j not in set(anchors)],dtype=int)
  assert len(anchors)==12 and len(eval_idx)==282
  lab=Y[i,anchors].astype(np.float32)
  mu=float(lab.mean()); sd=float(lab.std())
  if sd<1e-8:sd=1.0
  sy=torch.from_numpy((lab-mu)/sd)
  sx=torch.from_numpy(em[anchors]).float()
  predictions=[]
  with torch.inference_mode():
   for st in range(0,len(eval_idx),args.chunk):
    sub=eval_idx[st:st+args.chunk]
    qx=torch.from_numpy(em[sub]).float()
    preds,*extra=model.forward(sx,sy,qx,None,None,False,False)
    vals=preds.detach().cpu().reshape(-1).numpy()
    if len(vals)!=len(sub):raise RuntimeError(("SHAPE",preds.shape,len(sub)))
    predictions.extend(map(float,vals))
  predicted=np.array(predictions)
  if not np.isfinite(predicted).all():raise RuntimeError("NONFINITE")
  score=float(spearman(predicted,Y[i,eval_idx]))
  done["contexts"][target]={"spearman":score,"mean_support":mu,"std_support":sd,"anchors":anchors.tolist(),
                             "predictions":predictions if args.smoke else []}
  old.write_text(json.dumps(done,indent=2)+"\n")
  print("CONTEXT",i,target,"SPEARMAN",round(score,6),"elapsed",round(time.time()-t0,2),flush=True)
 if len(done["contexts"])==52:
  rows=np.array([done["contexts"][t]["spearman"] for t in targets])
  ra=np.array([frozen["scores"]["RA_SACT"]["per_context"][t] for t in targets])
  result={"status":"OFFICIAL_METALIC_ICL_CHECKPOINT_BENCHMARK_COMPLETE",
   "architecture":"official instadeepai/metalic ProteinNPTMetaSurrogate, pretrained seed 46, strict state_dict",
   "not_full_published_protocol":"No test-time finetuning; prediction via frozen in-context checkpoint with 12 support measurements standardized using support-only mean and std. Source-context auxiliary landscapes not available to Metalic; not equal information budget to RA-SACT.",
   "released_checkpoint_sha256":ck_sha,"source_repo_commit":"f066a1e02c0f16b84fca19053213506f12c7c5eb",
   "macro_spearman":float(rows.mean()),"v49_macro_spearman":float(ra.mean()),
   "v49_minus_metalic":bootstrap_diff(ra,rows),
   "per_context":dict(zip(targets,map(float,rows))),"target_calibration_labels":12,
   "partner_landscapes_used_by_metalic":0,"protected_holdout_opened":False,
   "torch":torch.__version__, "processing_seconds":time.time()-t0}
  (args.out/"result.json").write_text(json.dumps(result,indent=2)+"\n")
  print("COMPLETE",json.dumps({k:result[k] for k in ("macro_spearman","v49_minus_metalic")}),flush=True)
 else:print("PARTIAL_CONTEXTS",len(done["contexts"]),flush=True)
if __name__=="__main__":main()
