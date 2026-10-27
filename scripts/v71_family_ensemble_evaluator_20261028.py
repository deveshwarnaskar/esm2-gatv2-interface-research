"""V71 pre-frozen FIT-family heldout inference-only ensemble analysis."""
from pathlib import Path
import sys,json,hashlib,torch,statistics,time,collections,random
from torch.nn import functional as F

B=Path("/mnt/d/V65_Kaggle_Pilot_20261027")
ROOT=B
RESULTS=Path("/mnt/d/V71_Internal_Ensemble_20261028")
RESULTS.mkdir(parents=True,exist_ok=True)
sys.path.insert(0,str(B))
import v70_family_holdout as mod

FOLDS={
 "A":("2",),
 "B":("519","313","4","2268","1633","823","779","1572","38","1510","758",
 "58","1651","798","495","747","1061","2014","1072","1978","997","1952"),
 "C":("165",)
}
SEEDS=(11,23)
RECIPES=("base_logit_ensemble","base_probability_ensemble","graph_ensemble",
 "graph_10pct","graph_25pct","inverse_graph_10pct","disagreement_graph_25pct","uncertainty_graph_10pct")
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
 assert not set(FOLDS["A"]) & set(FOLDS["B"])
 assert not set(FOLDS["A"]) & set(FOLDS["C"])
 assert not set(FOLDS["B"]) & set(FOLDS["C"])
 backbone,alphabet,enc,dec=mod.load_pretrained(B/"smoke_assets",torch.device("cpu"))
 del enc,dec
 report={
   "status":"V71_FROZEN_FIT_FAMILY_ENSEMBLE",
   "parent_fit_count":935,"publisher_test_accessed":False,
   "original_dev_validation_accessed":False,
   "fit_sha256":sha(datafile),"frozen_feature_cache_sha256":sha(cachefile),
   "seeds":list(SEEDS),"recipe_list":list(RECIPES),
   "fold_scores":[], "model_checkpoint_sha256":{},
   "notes":"All model checkpoints trained with heldout family excluded, original FIT only. Native sequence used for scoring AFTER models frozen."
 }
 for fold,group in FOLDS.items():
  check=[r for r in rows if r["family"] in group]
  assert len(check)=={"A":189,"B":178,"C":395}[fold]
  for rec in check:
   assert rec["id"] in features
  prediction={}
  with torch.inference_mode():
   for seed in SEEDS:
    for arm in ("no_graph","gatv2"):
     folder=(B/"kaggle_v71_completed_output" if fold=="C" else B/"kaggle_v70_completed_output")
     name=f"v{71 if fold=='C' else 70}_{fold}_{arm}_seed{seed}.pt"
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
   uncertain=(pure.softmax(-1).max(-1).values<0.7)[:,None]
   scores={
    "base_logit_ensemble":pure,
    "base_probability_ensemble":(.5*B11.softmax(-1)+.5*B23.softmax(-1)).clamp_min(1e-12).log(),
    "graph_ensemble":gat,
    "graph_10pct":pure+0.10*raw,
    "graph_25pct":pure+0.25*raw,
    "inverse_graph_10pct":pure-0.10*raw,
    "disagreement_graph_25pct":pure+0.25*disagreement*raw,
    "uncertainty_graph_10pct":pure+0.10*uncertain*raw,
   }
   assert set(scores)==set(RECIPES)
   result.append({
    "id":row["id"],"family":row["family"],
    "disagreement_fraction":float(disagreement.float().mean()),
    "uncertain_fraction":float(uncertain.float().mean()),
    "per_seed_no_graph":{str(seed):fit_metric(prediction[(seed,"no_graph")][i],row) for seed in SEEDS},
    "recipes":{name:fit_metric(logits,row) for name,logits in scores.items()}
   })
  (RESULTS/f"v71_{fold}_heldout_per_complex.json").write_text(json.dumps(result,indent=2)+"\n")
  fold_scores={
   "fold":fold,"heldout_count":len(result),"family_count":len(set(r["family"] for r in result)),
   "interface":{name:avg([r["recipes"][name]["interface"] for r in result]) for name in RECIPES},
   "full":{name:avg([r["recipes"][name]["full"] for r in result]) for name in RECIPES},
   "contact_nll":{name:avg([r["recipes"][name]["contact_nll"] for r in result]) for name in RECIPES},
   "individual_baselines":{str(s):{
     metric:avg([r["per_seed_no_graph"][str(s)][metric] for r in result])
     for metric in ("interface","full","contact_nll")} for s in SEEDS},
   "disagreement_fraction":avg([r["disagreement_fraction"] for r in result]),
   "uncertain_fraction":avg([r["uncertain_fraction"] for r in result])
  }
  report["fold_scores"].append(fold_scores)
  (RESULTS/"v71_family_ensemble_report.json").write_text(json.dumps(report,indent=2)+"\n")
  print("FOLD_MEAN_INTERFACE",fold,json.dumps({key:round(100*v,3) for key,v in fold_scores["interface"].items()}),flush=True)
  del prediction
 assert len(report["fold_scores"])==3
 pairs={}
 for name in RECIPES:
  if name=="base_logit_ensemble":continue
  differences=[
    100*(fold["interface"][name]-fold["interface"]["base_logit_ensemble"])
    for fold in report["fold_scores"]]
  full=[
    100*(fold["full"][name]-fold["full"]["base_logit_ensemble"])
    for fold in report["fold_scores"]]
  pairs[name]={
    "gain_pp_by_fold":differences,
    "mean_interface_gain_pp":avg(differences),
    "positive_folds":sum(x>0 for x in differences),
    "mean_full_gain_pp":avg(full),
    "meets_internal_gate":all(x>0 for x in differences) and avg(full)>=-1.0 and avg(differences)>0
  }
 report["paired_recipes"]=pairs
 diffs=[]
 for fold in report["fold_scores"]:
  b=fold["interface"]["base_logit_ensemble"]
  mean_ind=.5*(fold["individual_baselines"]["11"]["interface"]+fold["individual_baselines"]["23"]["interface"])
  diffs.append(100*(b-mean_ind))
 report["baseline_ensemble_vs_average_individual_no_graph_pp_by_fold"]=diffs
 report["baseline_ensemble_positive_all_folds"]=all(x>0 for x in diffs)
 report["any_graph_recipe_meets_gate"]=any(v["meets_internal_gate"] for k,v in pairs.items() if k!="base_probability_ensemble")
 report["status"]="V71_FIT_FAMILY_ENSEMBLE_COMPLETE"
 report["runtime_sec"]=time.monotonic()-t
 (RESULTS/"v71_family_ensemble_report.json").write_text(json.dumps(report,indent=2)+"\n")
 print("V71_FINAL",json.dumps({
  "baseline_ensemble_vs_individual_pp_by_fold":diffs,
  "graph_recipe_gains_pp":{k:round(v["mean_interface_gain_pp"],4) for k,v in pairs.items()},
  "graph_positive_gate":report["any_graph_recipe_meets_gate"]
 },indent=2),flush=True)
if __name__=="__main__":main()
