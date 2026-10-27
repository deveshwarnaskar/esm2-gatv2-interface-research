"""PRE-FROZEN V65 replication evaluator.
Read ONLY 128 validation structures + public pretrained models + sealed checkpoints.
No training or independent final test content is ever loaded. No optimizer.
"""
import json,hashlib,pathlib,sys,time,collections,random,statistics
import torch
from torch.nn import functional as F
ROOT=pathlib.Path("/mnt/d/V65_Validation_Only_20261027")
sys.path.insert(0,str(ROOT))
import v65_model_replication as v
SEEDS=(7,11,23,37,51)
ARMS=("gatv2","mean","no_graph")
def digest(p):
 h=hashlib.sha256()
 with p.open("rb") as f:
  for b in iter(lambda:f.read(1048576),b""):h.update(b)
 return h.hexdigest()
def average(vals):return sum(vals)/len(vals)
def family_bootstrap(rows,arm1,arm2,metric):
 groups=collections.defaultdict(list)
 for row in rows:groups[row["family"]].append(row)
 keys=sorted(groups)
 diffs=[]
 rng=random.Random(20261027)
 for _ in range(2000):
  sample=[r for i in keys for r in groups[keys[rng.randrange(len(keys))]]]
  diffs.append(average([x[arm1][metric]-x[arm2][metric] for x in sample]))
 diffs.sort()
 return {"difference":average([x[arm1][metric]-x[arm2][metric] for x in rows]),
         "ci95":[diffs[49],diffs[1949]],"family_count":len(keys)}
def main():
 t0=time.monotonic()
 torch.set_num_threads(2)
 if (ROOT/"fit_fouratom.pt").exists() or (ROOT/"test_fouratom.pt").exists():
  raise RuntimeError("Non-validation input present")
 datafile=ROOT/"validation_fouratom.pt"
 structures=torch.load(datafile,map_location="cpu",weights_only=False)["examples"]
 if len(structures)!=128 or len({x["id"] for x in structures})!=128:
  raise RuntimeError("Validation count or identities unexpectedly changed")
 backbone,alphabet,encoder,decoder=v.load_pretrained(ROOT/"pretrained_public",torch.device("cpu"))
 cache=[]
 with torch.inference_mode():
  for idx,r in enumerate(structures):
   nt,nb=r["target_n"],r["binder_n"]
   xyz=torch.cat((r["target_coords"],r["binder_coords"]))[None]
   mask=torch.ones((1,nt+nb))
   rid=torch.cat((torch.arange(nt),torch.arange(nb)+nt+100))[None]
   chains=torch.cat((torch.ones(nt),torch.full((nb,),2)))[None]
   tokens=torch.ones((1,nt+nb),dtype=torch.long)
   tokens[0,:nt]=torch.tensor([v.CMLM_AA.index(a)+2 for a in r["target_seq"]])
   # One frozen encoder pass; no native binder tokens visible.
   # Encoder needs to be evaluated only once; decoder memory is full encoder result.
   memory=encoder(xyz,mask,residue_idx=rid,chain_idx=chains)
   h=memory["node_feats"][0]
   logits,_=decoder(prev_tokens=tokens,memory=memory,memory_mask=mask)
   lp=F.log_softmax(logits[0,nt:,2:22][:,v.CMLM_ORDER],dim=-1)
   cache.append({"id":r["id"],"target_h":h[:nt].cpu().float(),
      "binder_h":h[nt:].cpu().float(),"prior":lp.cpu()})
   if (idx+1)%32==0:print("VALIDATION_PRETRAINED",idx+1,flush=True)
 del encoder,decoder
 truth=[(torch.tensor([v.AA.index(a) for a in row["binder_seq"]]),
         row["contact_mask"].bool()) for row in structures]
 scores={}
 details={}
 for seed in SEEDS:
  for arm in ARMS:
   ckname=(f"v65_{arm}_seed7.pt" if seed==7 and arm!="no_graph"
           else f"v65_repl_{arm}_seed{seed}.pt")
   ckpath=ROOT/ckname
   ck=torch.load(ckpath,map_location="cpu",weights_only=False)
   if ck["arm"]!=arm or ck["seed"]!=seed or ck["steps"]!=3740 or ck["complete_epochs"]!=4:
    raise RuntimeError("Incomparable checkpoint "+ckname)
   model=v.GraphESM(backbone,alphabet,arm).eval()
   missing,extra=model.load_state_dict(ck["trainable"],strict=False)
   if extra or any(not k.startswith("backbone.") for k in missing):
    raise RuntimeError("Invalid checkpoint state "+ckname)
   rs=[]
   with torch.inference_mode():
    for row,feat,(native,contact) in zip(structures,cache,truth):
     lp=model(row,feat,torch.device("cpu"))
     pred=lp.argmax(-1)
     good=pred==native
     rs.append({"id":row["id"],"family":row["family"],
       "full":float(good.float().mean()),
       "contact":float(good[contact].float().mean()),
       "contact_nll":float(F.nll_loss(lp[contact].log_softmax(-1),native[contact]))})
   key=f"{seed}_{arm}"
   details[key]=rs
   scores[key]={"seed":seed,"arm":arm,"checkpoint_sha256":digest(ckpath),
        "full_accuracy":average([z["full"] for z in rs]),
        "interface_accuracy":average([z["contact"] for z in rs]),
        "contact_nll":average([z["contact_nll"] for z in rs])}
   print("SCORE",seed,arm,scores[key]["interface_accuracy"],flush=True)
   del model
 paired={}
 for seed in SEEDS:
  aligned=[]
  for gat,mean in zip(details[f"{seed}_gatv2"],details[f"{seed}_mean"]):
   if gat["id"]!=mean["id"] or gat["family"]!=mean["family"]:
    raise RuntimeError("Paired validation row mismatch")
   aligned.append({"family":gat["family"],"gat":gat,"mean":mean})
  paired[str(seed)]={
    "contact":family_bootstrap(aligned,"gat","mean","contact"),
    "full":family_bootstrap(aligned,"gat","mean","full")}
 new=[paired[str(seed)]["contact"]["difference"] for seed in (11,23,37,51)]
 report={"status":"V65_PREDECLARED_MULTI_SEED_VALIDATION",
  "validation_count":128,"validation_sha256":digest(datafile),
  "test_used":False,"fit_loaded":False,"weights_updated":False,
  "seed7_exploratory_not_independent":True,
  "replication_seeds":[11,23,37,51],
  "seed_results":scores,"gat_minus_mean_family_bootstrap":paired,
  "new_seeds_interface_gain_pp":[100*x for x in new],
  "new_seeds_mean_gain_pp":100*average(new),
  "new_seeds_sd_gain_pp":100*statistics.stdev(new),
  "positive_new_seeds":sum(x>0 for x in new),
  "limitations":"One held-aside development panel, no independent final test, no binding or functional assay, pretraining-overlap audit incomplete",
  "seconds":time.monotonic()-t0}
 (ROOT/"v65_matched_replication_validation_report.json").write_text(json.dumps(report,indent=2)+"\n")
 (ROOT/"v65_matched_replication_per_complex.json").write_text(json.dumps(details,indent=2)+"\n")
 print("FINAL_MULTI_SEED_RESULT",json.dumps({"gains_pp":report["new_seeds_interface_gain_pp"],
    "positive_new_seeds":report["positive_new_seeds"]},indent=2),flush=True)
if __name__=="__main__":main()
