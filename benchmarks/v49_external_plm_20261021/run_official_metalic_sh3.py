#!/usr/bin/env python3
"""Official frozen METALIC checkpoint on independently sourced MYO3 SH3 panels.
Compare 19 mutation measurements at one source-selected site per target,
then rank 19 mutants separately at 52 held-out positions (8 targets x 52 panels).
Official instadeepai/metalic model + strict checkpoint, no test-time fine-tune.
"""
from __future__ import annotations
import argparse,hashlib,importlib.util,json,os,sys,time
from pathlib import Path
import numpy as np
import torch
ROOT=Path("/mnt/d/RA_SACT_ExternalBenchmark_20261021")
COMP=ROOT/"comparison"
MROOT=ROOT/"external_official/metalic"
sys.path[:0]=[str(MROOT),str(COMP)]
from omegaconf import OmegaConf
from compare_v49_jun import bootstrap_diff,hash_file
SHAS={
"Aim21":"a59795affae954175a6a6705ad63435a198c7185b330358d7c3dc7c64e4175f6",
"Arc18":"b408c4c982807d189d3010b07663882dc2f20e86bfd9ffaae09293c1d8d73c29",
"Bbc1":"f17309ea043f46e5aec35bc0a14e3823502fd26bae8a6c589bbbed8fd5e427b2",
"Bzz1":"ebc71baeca45fa922bd9f073a6d4e0c978498bdd2722628c47d6fe8a5ccc58e5",
"Lsb3":"b53748468b783843d9b17b8ee4bb1db65e5a8a2d3145aa51832350ae84fd9fbd",
"Osh2":"80575a65c3acf545d4ac7549799e2c1751ae6deb5da7a0af09afcbd45214d61d",
"Pan1":"d4d7a4bf74938c1dbb1101962bae5efe182cd71ca6656be4715a4b65899a639a",
"Srv2":"7ef8542e9dd6d4e4ff4bba1cfd78d6061252d4eb6606762a17369e2c1edbe53c"}
def main():
 ap=argparse.ArgumentParser();ap.add_argument("--chunk",type=int,default=100)
 ap.add_argument("--smoke",action="store_true")
 ap.add_argument("--out",type=Path,default=COMP/"metalic_sh3_icl_chunk100")
 a=ap.parse_args();a.out.mkdir(exist_ok=True,parents=True)
 torch.set_num_threads(3);torch.manual_seed(20261021);np.random.seed(20261021)
 os.environ["HF_HOME"]=str(ROOT/"hf_model_cache")
 os.environ["TORCH_HOME"]=str(ROOT/"torch_model_cache")
 os.environ["HF_HUB_DISABLE_TELEMETRY"]="1"
 os.environ["TOKENIZERS_PARALLELISM"]="false"
 src=ROOT/"public_inputs/sh3_dms"
 for name,sha in SHAS.items():assert hash_file(src/f"{name}_MYO3_Myo3.dat")==sha,name
 spec=importlib.util.spec_from_file_location("frozen_sh3_loader",ROOT/"source_v49/scripts/experiments/run_v19_reference_kernel_sh3_myo3_confirmation.py")
 loader=importlib.util.module_from_spec(spec)
 spec.loader.exec_module(loader)
 wt,Y3,rowcounts=loader.load_native_myo3_panels(src)
 assert wt=="PKFEAAYDFPGSGSSSELPLKKGDIVFISRDEPSGWSLAKLLDGSKEGWVPTAYMTPYK"
 assert len(wt)==59 and Y3.shape==(58,8,20)
 aa=loader.AA
 targets=loader.TARGETS
 folds=loader.FOLDS
 keys=[];flat=[]
 for p in range(58):
  for alt in aa:
   if alt!=wt[p]:
    keys.append((p+1,wt[p],alt))
    flat.append(np.asarray(Y3[p,:,loader.AAIDX[alt]],dtype=np.float64))
 Y=np.stack(flat,axis=1)
 assert Y.shape==(8,58*19) and np.isfinite(Y).all()
 arch=json.loads((ROOT/"source_v49/results/v26_sh3_matched_onepanel_baselines_20261010/result.json").read_text())
 print("SH3_SOURCE_HARD_CHECKS_PASS",len(keys),"targets",targets,flush=True)
 archive_sites=arch["anchors_by_fold_1based"]
 foldmap={}
 for fold,test in folds.items():
   srcind=[targets.index(t) for t in targets if t not in test]
   score=[]
   for p in range(58):
    score.append(float(Y[srcind,p*19:(p+1)*19].var(axis=0).mean()))
   order=sorted(range(58),key=lambda p:(-score[p],p))[:6]
   assert [p+1 for p in order]==archive_sites[str(fold)],(fold,order,archive_sites[str(fold)])
   for name in test:foldmap[name]=(fold,order)
 print("FROZEN_SH3_ANCHOR_FOLDS_REPRODUCED",flush=True)
 from meta.dataclasses import Candidate
 from meta.models.metasurrogate import ProteinNPTMetaSurrogate
 cfg=OmegaConf.load(MROOT/"config/surrogate/metanpt.yaml")
 cfg.train_config.num_finetune_at_eval=0;cfg.train_config.query_size=a.chunk;cfg.train_config.default_query_sz=a.chunk
 model=ProteinNPTMetaSurrogate(name=cfg.name,model_config=cfg.model_config,train_config=cfg.train_config)
 ck=MROOT/"checkpoint_seed_46.pt";sha=hash_file(ck)
 weights=torch.load(ck,weights_only=True,map_location="cpu",mmap=True)["model"]
 model.load_state_dict(weights,strict=True);del weights
 model.eval();print("METALIC_OFFICIAL_SH3_LOADED",flush=True)
 mut=[Candidate(wt[:p-1]+alt+wt[p:]) for p,w,alt in keys]
 cache=a.out/"mutant_embeddings.npy"
 if cache.exists():emb=np.load(cache)
 else:
  emb=np.concatenate([model.embed(mut[i:i+16]).detach().cpu().numpy() for i in range(0,len(mut),16)],axis=0)
  np.save(cache,emb)
 assert emb.shape[0]==1102
 print("SH3_EMBED_SHAPE",emb.shape,flush=True)
 partial=a.out/"result_partial.json";done=json.loads(partial.read_text()) if partial.exists() else {"targets":{}}
 t0=time.time()
 for it,name in enumerate(targets):
  if a.smoke and it>0:break
  if name in done["targets"]:continue
  fold,anchors=foldmap[name];primary=anchors[0];tindex=targets.index(name)
  ai=np.array(list(range(primary*19,(primary+1)*19)),dtype=int)
  evalsites=[p for p in range(58) if p not in set(anchors)]
  ev=np.array([j for p in evalsites for j in range(p*19,(p+1)*19)],dtype=int)
  assert len(ai)==19 and len(evalsites)==52 and len(ev)==988 and not (set(ai)&set(ev))
  lab=Y[tindex,ai].astype(np.float32)
  mu=float(lab.mean());sd=float(lab.std());sd=sd if sd>1e-8 else 1.
  sx=torch.from_numpy(emb[ai]).float();sy=torch.from_numpy((lab-mu)/sd).float()
  pred=[]
  with torch.inference_mode():
   for pos in range(0,len(ev),a.chunk):
    sub=ev[pos:pos+a.chunk]
    out,*_=model.forward(sx,sy,torch.from_numpy(emb[sub]).float(),None,None,False,False)
    vals=out.detach().cpu().reshape(-1).numpy()
    assert len(vals)==len(sub)
    pred.extend(map(float,vals))
  pred=np.array(pred).reshape(52,19)
  from scipy.stats import spearmanr
  truth=np.stack([Y[tindex,p*19:(p+1)*19] for p in evalsites])
  panel_scores=np.array([float(spearmanr(truth[j],pred[j]).statistic) for j in range(52)])
  assert np.isfinite(panel_scores).all()
  done["targets"][name]={"mean_panel_spearman":float(panel_scores.mean()),"panel_spearman":panel_scores.tolist(),
    "fold":fold,"calibration_site_1based":primary+1,"heldout_sites_1based":[p+1 for p in evalsites]}
  partial.write_text(json.dumps(done,indent=2)+"\n")
  print("SH3",name,"PANEL_SPEARMAN",round(float(panel_scores.mean()),6),"TARGETS_DONE",len(done["targets"]),"elapsed",round(time.time()-t0,1),flush=True)
 if len(done["targets"])==8:
  vals=np.array([done["targets"][t]["mean_panel_spearman"] for t in targets])
  ref=np.array([arch["per_target"]["SIMPLE_SELECTOR"][t]["spearman"] for t in targets])
  assert abs(ref.mean()-0.7661099865)<1e-6
  result={"status":"OFFICIAL_METALIC_ICL_MY03_SH3_COMPARISON_COMPLETE",
    "not_full_published_protocol":"Frozen pretrained in-context-only METALIC no test-time fine-tuning, 19 target calibration mutations on one train-selected site, no sibling source landscapes unlike V49",
    "checksum_verified":True,"official_checkpoint_sha256":sha,"source_repo_commit":"f066a1e02c0f16b84fca19053213506f12c7c5eb",
    "calibration_mutations":19,"evaluation_sites_per_partner":52,"eval_mutations_per_partner":988,
    "metalic_macro_panel_spearman":float(vals.mean()),"v49_baseline_macro_panel_spearman":float(ref.mean()),
    "v49_minus_metalic_bootstrap_over_8_partners":bootstrap_diff(ref,vals),
    "metalic_per_partner":dict(zip(targets,map(float,vals))),
    "archived_v49_fallback_per_partner":dict(zip(targets,map(float,ref))),
    "protected_final_holdout_opened":False,
    "runtime_seconds":time.time()-t0}
  (a.out/"result.json").write_text(json.dumps(result,indent=2)+"\n")
  print("RESULT",json.dumps({k:result[k] for k in ("metalic_macro_panel_spearman","v49_baseline_macro_panel_spearman","v49_minus_metalic_bootstrap_over_8_partners")}),flush=True)
if __name__=="__main__":main()
