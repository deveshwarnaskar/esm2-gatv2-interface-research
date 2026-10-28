"""V71 pre-frozen FIT-family heldout inference-only ensemble analysis."""
from pathlib import Path
import sys,json,hashlib,torch,statistics,time,collections,random
from torch.nn import functional as F

B=Path("/mnt/d/V65_Kaggle_Pilot_20261027")
ROOT=B
RESULTS=Path("/mnt/d/V73_Family_D_Confirmation_20261028")
RESULTS.mkdir(parents=True,exist_ok=True)
sys.path.insert(0,str(B))
import v70_family_holdout as mod

FOLDS={"D":('10', '1109', '1258', '1542', '1574', '1639', '2047', '2050', '209', '2124', '2541', '2575', '346', '362', '43', '51', '591', '663', '708', '880')}
SEEDS=(11,23)
RECIPES=("base_logit_ensemble","disagreement_graph_25pct")
def sha(p):
 h=hashlib.sha256()
 with p.open("rb") as f:
  for c in iter(lambda:f.read(1048576),b""):h.update(c)
 return h.hexdigest()
def avg(x):return sum(x)/len(x)
def fit_metric(logits,row):
 truth=torch.tensor([mod.AA.index(a) for a in row["binder_seq"]],dtype=torch.long)
 hit=(logits.argmax(-1)==truth)
 c=row["contact_mask"].bool()
 return {
  "interface":float(hit[c].float().mean()),
  "full":float(hit.float().mean()),
  "contact_nll":float(F.nll_loss(logits[c].log_softmax(-1),truth[c]))
 }
def main():
 t=time.monotonic()
 torch.set_num_threads(2)
 datafile=B/"smoke_assets/fit_fouratom.pt"
 cachefile=B/"kaggle_completed_v4_output/v65_cmlm_features_fit.pt"
 rows=torch.load(datafile,weights_only=False,map_location="cpu")["examples"]
 assert len(rows)==935
 cachepack=torch.load(cachefile,weights_only=False,map_location="cpu")
 assert cachepack["fit_count"]==935
 features={p["id"]:p for p in cachepack["cmlm"]}
 assert {r["id"] for r in rows}==set(features)
 assert len(FOLDS["D"])==20
 assert sum(r["family"] in FOLDS["D"] for r in rows)==173
 backbone,alphabet,enc,dec=mod.load_pretrained(B/"smoke_assets",torch.device("cpu"))
 del enc,dec
 report={
   "status":"V73_FROZEN_DISAGREEMENT_FAMILY_D",
   "parent_fit_count":935,"publisher_test_accessed":False,
   "original_dev_validation_accessed":False,
   "fit_sha256":sha(datafile),"frozen_feature_cache_sha256":sha(cachefile),
   "seeds":list(SEEDS),"recipe_list":list(RECIPES),
   "fold_scores":[], "model_checkpoint_sha256":{},
   "notes":"All model checkpoints trained with heldout family excluded, original FIT only. Native sequence used for scoring AFTER models frozen."
 }
 for fold,group in FOLDS.items():
  check=[r for r in rows if r["family"] in group]
  assert len(check)==173 and fold=="D"
  for rec in check:
   assert rec["id"] in features
  prediction={}
  with torch.inference_mode():
   for seed in SEEDS:
    for arm in ("no_graph","gatv2"):
     folder=B/"kaggle_v73_completed_output"
     name=f"v73_{fold}_{arm}_seed{seed}.pt"
     p=folder/name
     ck=torch.load(p,weights_only=False,map_location="cpu")
     assert ck["fold"]==fold and ck["seed"]==seed and ck["arm"]==arm
     assert ck["epochs_completed"]==4 and ck["steps"]==4*ck["train_count"]
     assert set(group)==set(ck["heldout_family_ids"])
     assert not set(group)&set(ck["train_family_ids"])
     graph=mod.GraphESM(backbone,alphabet,arm).eval()
     missing,unexpected=graph.load_state_dict(ck["trainable_state"],strict=False)
     assert not unexpected and all(s.startswith("backbone.") for s in missing)
     graph.requires_grad_(False)
     prediction[(seed,arm)]=[graph(r,features[r["id"]],torch.device("cpu")).cpu() for r in check]
     report["model_checkpoint_sha256"][f"{fold}_{seed}_{arm}"]=sha(p)
     print("PREDICTED",fold,seed,arm,"heldout",len(check),flush=True)
     del graph
  result=[]
  for i,row in enumerate(check):
   B11=prediction[(11,"no_graph")][i];B23=prediction[(23,"no_graph")][i]
   G11=prediction[(11,"gatv2")][i];G23=prediction[(23,"gatv2")][i]
   pure=(B11+B23)/2
   gat=(G11+G23)/2
   raw=gat-pure
   disagreement=(B11.argmax(-1)!=B23.argmax(-1))[:,None]
   scores={
    "base_logit_ensemble":pure,
    "disagreement_graph_25pct":pure+0.25*disagreement*raw,
   }
   assert set(scores)==set(RECIPES)
   result.append({
    "id":row["id"],"family":row["family"],
    "disagreement_fraction":float(disagreement.float().mean()),
    "per_seed_no_graph":{str(seed):fit_metric(prediction[(seed,"no_graph")][i],row) for seed in SEEDS},
    "recipes":{name:fit_metric(logits,row) for name,logits in scores.items()}
   })
  (RESULTS/f"v73_{fold}_heldout_per_complex.json").write_text(json.dumps(result,indent=2)+"\n")
  fold_scores={
   "fold":fold,"heldout_count":len(result),"family_count":len(set(r["family"] for r in result)),
   "interface":{name:avg([r["recipes"][name]["interface"] for r in result]) for name in RECIPES},
   "full":{name:avg([r["recipes"][name]["full"] for r in result]) for name in RECIPES},
   "contact_nll":{name:avg([r["recipes"][name]["contact_nll"] for r in result]) for name in RECIPES},
   "individual_baselines":{str(s):{
     metric:avg([r["per_seed_no_graph"][str(s)][metric] for r in result])
     for metric in ("interface","full","contact_nll")} for s in SEEDS},
   "disagreement_fraction":avg([r["disagreement_fraction"] for r in result]),
  }
  report["fold_scores"].append(fold_scores)
  (RESULTS/"v73_frozen_family_D_report.json").write_text(json.dumps(report,indent=2)+"\n")
  print("FOLD_MEAN_INTERFACE",fold,json.dumps({key:round(100*v,3) for key,v in fold_scores["interface"].items()}),flush=True)
  del prediction
 assert len(report["fold_scores"])==1
 f=report["fold_scores"][0]
 gain=100*(f["interface"]["disagreement_graph_25pct"]-f["interface"]["base_logit_ensemble"])
 full=100*(f["full"]["disagreement_graph_25pct"]-f["full"]["base_logit_ensemble"])
 report["predeclared_primary_interface_gain_pp"]=gain
 report["predeclared_full_accuracy_gain_pp"]=full
 report["predeclared_confirmatory_internal_gate_pass"]=gain>0 and full>=-1
 report["status"]="V73_FOURTH_FAMILY_CONFIRMATION_COMPLETE"
 report["runtime_sec"]=time.monotonic()-t
 (RESULTS/"v73_frozen_family_D_report.json").write_text(json.dumps(report,indent=2)+"\n")
 print("V73_FINAL",json.dumps({"gain_pp":gain,"full_gain_pp":full,"pass":report["predeclared_confirmatory_internal_gate_pass"]}),flush=True)
if __name__=="__main__":main()
