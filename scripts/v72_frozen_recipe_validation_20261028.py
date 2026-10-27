"""V72 locked single selected graph recipe evaluated on prior development VAL.
Zero FIT or original publisher TEST input, zero training, no adaptive tuning.
"""
from pathlib import Path
import sys,json,hashlib,torch,time,statistics,collections,random
from torch.nn import functional as F
ROOT=Path("/mnt/d/V72_Validation_Only_20261028")
sys.path.insert(0,str(ROOT))
import v72_model_definition as v

SEEDS=(11,23,37,51)
def sha(p):
 h=hashlib.sha256()
 with p.open("rb") as f:
  for b in iter(lambda:f.read(1048576),b""):h.update(b)
 return h.hexdigest()
def avg(x):return sum(x)/len(x)
def metric(logits,row):
 truth=torch.tensor([v.AA.index(c) for c in row["binder_seq"]])
 c=row["contact_mask"].bool()
 hits=logits.argmax(-1)==truth
 return {"full":float(hits.float().mean()),
   "interface":float(hits[c].float().mean()),
   "contact_nll":float(F.nll_loss(logits[c].log_softmax(-1),truth[c]))}
def bootstrap(records,left,right,field):
 groups=collections.defaultdict(list)
 for r in records:groups[r["family"]].append(r)
 fam=sorted(groups)
 rng=random.Random(20261028)
 diffs=[]
 for i in range(3000):
  chosen=[r for _ in fam for r in groups[fam[rng.randrange(len(fam))]]]
  diffs.append(avg([r[left][field]-r[right][field] for r in chosen]))
 diffs.sort()
 return {"paired_mean_difference":avg([r[left][field]-r[right][field] for r in records]),
         "descriptive_family_bootstrap_ci95":[diffs[74],diffs[2924]],
         "family_count":len(fam)}
def main():
 start=time.monotonic()
 torch.set_num_threads(2)
 assert not (ROOT/"fit_fouratom.pt").exists()
 assert not (ROOT/"test_fouratom.pt").exists()
 path=ROOT/"validation_fouratom.pt"
 data=torch.load(path,weights_only=False,map_location="cpu")["examples"]
 assert len(data)==128 and len({r["id"] for r in data})==128
 backbone,alpha,encoder,decoder=v.load_pretrained(ROOT/"pretrained_public",torch.device("cpu"))
 feats=[]
 with torch.inference_mode():
  for i,r in enumerate(data):
   nt,nb=r["target_n"],r["binder_n"]
   xyz=torch.cat((r["target_coords"],r["binder_coords"]))[None]
   mask=torch.ones((1,nt+nb))
   rid=torch.cat((torch.arange(nt),torch.arange(nb)+nt+100))[None]
   chains=torch.cat((torch.ones(nt),torch.full((nb,),2)))[None]
   prev=torch.ones((1,nt+nb),dtype=torch.long)
   prev[0,:nt]=torch.tensor([v.CMLM_AA.index(a)+2 for a in r["target_seq"]])
   hidden=encoder(xyz,mask,residue_idx=rid,chain_idx=chains)
   logits,_=decoder(prev_tokens=prev,memory=hidden,memory_mask=mask)
   logprior=F.log_softmax(logits[0,nt:,2:22][:,v.CMLM_ORDER],dim=-1)
   h=hidden["node_feats"][0]
   feats.append({"id":r["id"],"target_h":h[:nt].cpu().float(),
      "binder_h":h[nt:].cpu().float(),"prior":logprior.cpu()})
   if (i+1)%32==0:print("FROZEN_DEV_VAL_CMLM",i+1,flush=True)
 del encoder,decoder

 checkpoints={}
 preds={}
 # Keep true 4-seed baseline; graph only 2 seeds as frozen V71 recipe.
 for seed,arm in ([(s,"no_graph") for s in SEEDS]+[(s,"gatv2") for s in (11,23)]):
  name=(f"v65_repl_no_graph_seed{seed}.pt" if arm=="no_graph"
         else f"v68_local_frame_gatv2_seed{seed}.pt")
  cp=ROOT/name
  saved=torch.load(cp,map_location="cpu",weights_only=False)
  assert saved["arm"]==arm and saved["seed"]==seed and saved["steps"]==3740 and saved["complete_epochs"]==4
  if arm=="gatv2":assert saved["edge_frame"]=="binder_N_CA_C_SO3_invariant"
  model=v.GraphESM(backbone,alpha,arm).eval()
  missing,extra=model.load_state_dict(saved["trainable"],strict=False)
  assert not extra and all(q.startswith("backbone.") for q in missing)
  model.requires_grad_(False)
  checkpoints[f"{seed}_{arm}"]=sha(cp)
  with torch.inference_mode():
   preds[f"{seed}_{arm}"]=[model(row,feat,torch.device("cpu")).cpu()
       for row,feat in zip(data,feats)]
  print("V72_LOADED_SCORED",seed,arm,flush=True)
  del model

 results=[]
 for i,row in enumerate(data):
  B11=preds["11_no_graph"][i]; B23=preds["23_no_graph"][i]
  G11=preds["11_gatv2"][i]; G23=preds["23_gatv2"][i]
  baseline=(B11+B23)/2
  stronger=(B11+B23+preds["37_no_graph"][i]+preds["51_no_graph"][i])/4
  graph=(G11+G23)/2
  disagreement=(B11.argmax(-1)!=B23.argmax(-1))[:,None]
  blend=baseline+0.25*disagreement*(graph-baseline)
  scores={
   "no_graph_2_seed":metric(baseline,row),
   "no_graph_4_seed":metric(stronger,row),
   "disagreement_gated_25pct_graph":metric(blend,row),
   "no_graph_seed11":metric(B11,row),
   "no_graph_seed23":metric(B23,row),
  }
  results.append({
   "id":row["id"],"family":row["family"],
   "disagreement_fraction":float(disagreement.float().mean()),
   "fraction_prediction_changed_vs_2_seed_base":float(
       (blend.argmax(-1)!=baseline.argmax(-1)).float().mean()),
   "metrics":scores
  })
 folds=[]
 for k in ("no_graph_2_seed","no_graph_4_seed","disagreement_gated_25pct_graph",
   "no_graph_seed11","no_graph_seed23"):
  folds.append({"model":k,
   "interface_percent":100*avg([r["metrics"][k]["interface"] for r in results]),
   "full_percent":100*avg([r["metrics"][k]["full"] for r in results]),
   "contact_nll":avg([r["metrics"][k]["contact_nll"] for r in results])})
 compares={}
 for base in ("no_graph_2_seed","no_graph_4_seed"):
  a=[]
  for r in results:
   a.append({"family":r["family"],"gated":r["metrics"]["disagreement_gated_25pct_graph"],
             "base":r["metrics"][base]})
  compares[f"gated_minus_{base}"]={
   "interface":bootstrap(a,"gated","base","interface"),
   "full":bootstrap(a,"gated","base","full"),
   "contact_nll":bootstrap(a,"gated","base","contact_nll")
  }
 lookup={m["model"]:m for m in folds}
 baseline=lookup["no_graph_2_seed"]["interface_percent"]
 strong=lookup["no_graph_4_seed"]["interface_percent"]
 gated=lookup["disagreement_gated_25pct_graph"]["interface_percent"]
 full_delta=lookup["disagreement_gated_25pct_graph"]["full_percent"]-lookup["no_graph_2_seed"]["full_percent"]
 success=gated>baseline and gated>strong and full_delta>=-1.0
 report={
  "status":"V72_FROZEN_DEV_VALIDATION_COMPLETE",
  "validation_count":128,"previously_repeated_panel":True,
  "original_publisher_TEST_used":False,"FIT_used":False,
  "new_training_done":False,
  "frozen_recipe":"2-seed no-graph mean logit plus 0.25 graph mean difference only if no-graph seed11 != seed23 argmax",
  "selected_recipe_source":"V71 preregistered inner FIT family A/B/C, 3/3 positive",
  "predeclared_transfer_gate_passed":success,
  "model_scores":folds,"paired_comparisons":compares,
  "model_checkpoint_SHA256":checkpoints,
  "mean_disagreement_fraction":avg([r["disagreement_fraction"] for r in results]),
  "mean_actual_changed_prediction_fraction":avg([r["fraction_prediction_changed_vs_2_seed_base"] for r in results]),
  "full_gain_pp_vs_2_seed_base":full_delta,
  "dev_validation_sha256":sha(path),
  "elapsed_seconds":time.monotonic()-start,
  "limitations":"Previously visited development validation, not sealed publisher final test; 75 family clusters, native complex inverse folding only, no measured binding, no de novo mechanism proof."
 }
 (ROOT/"v72_frozen_recipe_validation_report.json").write_text(json.dumps(report,indent=2)+"\n")
 (ROOT/"v72_frozen_recipe_per_complex.json").write_text(json.dumps(results,indent=2)+"\n")
 print("V72_FINAL",json.dumps({"gate":success,"gated":gated,"2seed_base":baseline,"4seed_base":strong,
    "delta_2seed_pp":gated-baseline,"delta_4seed_pp":gated-strong},indent=2),flush=True)
if __name__=="__main__":main()
