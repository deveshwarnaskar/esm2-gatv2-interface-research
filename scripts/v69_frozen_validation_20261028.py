"""V69 frozen *development-only* validation, committed before V69 training.

Loads only 128 previously reserved VALIDATION structures, four baseline
checkpoints, 8 saved signed-graph adapters, public frozen pretrained weights.
No FIT and no publisher final TEST data accessed.
"""
import pathlib,sys,time,hashlib,json,statistics,random,collections
import torch
from torch.nn import functional as F
ROOT=pathlib.Path("/mnt/d/V69_Validation_Only_20261028")
sys.path.insert(0,str(ROOT))
import v69_model_definition as v69

SEEDS=(11,23,37,51)
ARMS=("aligned","shuffled")
def sha(p):
 h=hashlib.sha256()
 with p.open("rb") as f:
  for b in iter(lambda:f.read(1048576),b""):h.update(b)
 return h.hexdigest()
def mean(x):return sum(x)/len(x)
def metrics(logits,row,delta=None,gate=None):
 truth=torch.tensor([v69.AA.index(a) for a in row["binder_seq"]])
 c=row["contact_mask"].bool()
 correct=logits.argmax(-1)==truth
 out={
  "full":float(correct.float().mean()),
  "interface":float(correct[c].float().mean()),
  "contact_nll":float(F.nll_loss(logits[c].log_softmax(-1),truth[c]))
 }
 if delta is not None:
  out.update({
   "correction_abs_avg":float(delta.abs().mean()),
   "correction_abs_max":float(delta.abs().max()),
   "signed_gate_negative_fraction":float((gate<0).float().mean()),
   "signed_gate_mean":float(gate.mean()),
   "correction_changes_pred_fraction":None
  })
 return out
def bootstrap(rows,a,b,field):
 groups=collections.defaultdict(list)
 for r in rows:groups[r["family"]].append(r)
 fam=sorted(groups)
 rng=random.Random(20261028)
 draws=[]
 for _ in range(2000):
  sample=[r for _ in fam for r in groups[fam[rng.randrange(len(fam))]]]
  draws.append(mean([r[a][field]-r[b][field] for r in sample]))
 draws.sort()
 return {"difference":mean([r[a][field]-r[b][field] for r in rows]),
 "ci95_descriptive_family_bootstrap":[draws[49],draws[1949]],"families":len(fam)}
def main():
 start=time.monotonic()
 torch.set_num_threads(2)
 if (ROOT/"fit_fouratom.pt").exists() or (ROOT/"test_fouratom.pt").exists():
  raise RuntimeError("Forbidden dataset present in validation-only directory")
 path=ROOT/"validation_fouratom.pt"
 val=torch.load(path,weights_only=False,map_location="cpu")["examples"]
 assert len(val)==128 and len({r["id"] for r in val})==128
 backbone,alphabet,encoder,decoder=v69.load_pretrained(ROOT/"pretrained_public",torch.device("cpu"))
 cache={}
 with torch.inference_mode():
  for i,r in enumerate(val):
   nt,nb=r["target_n"],r["binder_n"]
   xyz=torch.cat((r["target_coords"],r["binder_coords"]))[None]
   mask=torch.ones((1,nt+nb))
   rid=torch.cat((torch.arange(nt),torch.arange(nb)+nt+100))[None]
   chains=torch.cat((torch.ones(nt),torch.full((nb,),2)))[None]
   prev=torch.ones((1,nt+nb),dtype=torch.long)
   prev[0,:nt]=torch.tensor([v69.CMLM_AA.index(a)+2 for a in r["target_seq"]])
   h=encoder(xyz,mask,residue_idx=rid,chain_idx=chains)
   logits,_=decoder(prev_tokens=prev,memory=h,memory_mask=mask)
   prior=F.log_softmax(logits[0,nt:,2:22][:,v69.CMLM_ORDER],dim=-1)
   node=h["node_feats"][0]
   cache[r["id"]]={"id":r["id"],"prior":prior.cpu(),"target_h":node[:nt].cpu().float(),"binder_h":node[nt:].cpu().float()}
   if (i+1)%32==0:print("VAL_FROZEN_PRETRAINED",i+1,flush=True)
 del encoder,decoder
 all_scores={}
 per_complex={}
 for seed in SEEDS:
  baseline_ck=ROOT/f"v65_repl_no_graph_seed{seed}.pt"
  ck=torch.load(baseline_ck,weights_only=False,map_location="cpu")
  assert ck["arm"]=="no_graph" and ck["seed"]==seed and ck["steps"]==3740 and ck["complete_epochs"]==4
  base=v69.GraphESM(backbone,alphabet,"no_graph").eval()
  missing,extra=base.load_state_dict(ck["trainable"],strict=False)
  assert not extra and all(k.startswith("backbone.") for k in missing)
  base.requires_grad_(False)
  frozen_preds={}
  base_rows=[]
  with torch.inference_mode():
   for r in val:
    out=base(r,cache[r["id"]],torch.device("cpu"))
    frozen_preds[r["id"]]=out
    base_rows.append({"id":r["id"],"family":r["family"],**metrics(out,r)})
  per_complex[f"{seed}_baseline"]=base_rows
  all_scores[f"{seed}_baseline"]={
   "arm":"baseline","seed":seed,"ckpt_sha256":sha(baseline_ck),
   "macro_interface":mean([r["interface"] for r in base_rows]),
   "macro_full":mean([r["full"] for r in base_rows]),
   "macro_contact_nll":mean([r["contact_nll"] for r in base_rows])
  }
  del base
  for arm in ARMS:
   chkpt=ROOT/f"v69_signed_{arm}_seed{seed}.pt"
   res=torch.load(chkpt,map_location="cpu",weights_only=False)
   assert res["arm"]==arm and res["seed"]==seed and res["steps"]==3740 and res["complete_epochs"]==4
   assert res["baseline_ck_sha256"]==sha(baseline_ck) and res["fit_only"] and not res["validation_used"] and not res["test_used"]
   gate=v69.SignedGatedResidual().eval()
   gate.load_state_dict(res["model_state"],strict=True)
   preds=[]
   with torch.inference_mode():
    for r in val:
     base_logits=frozen_preds[r["id"]]
     logits,delta,g=gate(r,cache[r["id"]],base_logits,arm,seed)
     if float(delta.abs().max())>0.500001:raise RuntimeError("Bound violation on validation")
     adjacency=torch.zeros(r["binder_n"],dtype=torch.bool)
     adjacency[r["edge_index"][1]]=True
     assert torch.count_nonzero(delta[~adjacency])==0
     m=metrics(logits,r,delta,g)
     m["correction_changes_pred_fraction"]=float((logits.argmax(-1)!=base_logits.argmax(-1)).float().mean())
     preds.append({"id":r["id"],"family":r["family"],**m})
   name=f"{seed}_{arm}"
   per_complex[name]=preds
   all_scores[name]={
    "seed":seed,"arm":arm,"ckpt_sha256":sha(chkpt),
    "baseline_ckpt_sha256":res["baseline_ck_sha256"],
    "macro_interface":mean([r["interface"] for r in preds]),
    "macro_full":mean([r["full"] for r in preds]),
    "macro_contact_nll":mean([r["contact_nll"] for r in preds]),
    "signed_gate_negative_fraction":mean([r["signed_gate_negative_fraction"] for r in preds]),
    "mean_abs_score_correction":mean([r["correction_abs_avg"] for r in preds]),
    "fraction_pred_changed_vs_baseline":mean([r["correction_changes_pred_fraction"] for r in preds])
   }
   print("VAL_V69",name,"INTERFACE_PERCENT",round(100*all_scores[name]["macro_interface"],4),
     "GATE_NEGATIVE",round(all_scores[name]["signed_gate_negative_fraction"],4),flush=True)
   del gate
 contrast_defs=(
   ("aligned","baseline","aligned_minus_baseline"),
   ("aligned","shuffled","aligned_minus_shuffled"),
   ("shuffled","baseline","shuffled_minus_baseline")
 )
 comparisons={}
 for a,b,label in contrast_defs:
  byseed={}
  for seed in SEEDS:
   x=per_complex[f"{seed}_{a}"]
   y=per_complex[f"{seed}_{b}"]
   rows=[]
   for l,r in zip(x,y):
    assert l["id"]==r["id"] and l["family"]==r["family"]
    rows.append({"family":l["family"],"a":l,"b":r})
   byseed[str(seed)]={
    "interface":bootstrap(rows,"a","b","interface"),
    "full":bootstrap(rows,"a","b","full"),
    "nll":bootstrap(rows,"a","b","contact_nll")
   }
  gains=[100*byseed[str(seed)]["interface"]["difference"] for seed in SEEDS]
  comparisons[label]={
    "interface_gain_pp_by_seed":gains,
    "mean_interface_gain_pp":statistics.mean(gains),
    "sd_seeds_pp":statistics.stdev(gains),
    "positive_seeds":sum(x>0 for x in gains),
    "by_seed_family_bootstrap":byseed
  }
 p=comparisons["aligned_minus_baseline"]
 q=comparisons["aligned_minus_shuffled"]
 full_effects=[100*(all_scores[f"{seed}_aligned"]["macro_full"]-all_scores[f"{seed}_baseline"]["macro_full"]) for seed in SEEDS]
 success=p["mean_interface_gain_pp"]>0 and q["mean_interface_gain_pp"]>0 and p["positive_seeds"]>=3 and q["positive_seeds"]>=3 and statistics.mean(full_effects)>=-1.0
 report={
  "status":"V69_FROZEN_SIGNED_GATE_VAL_COMPLETE",
  "validation_count":128,"validation_sha256":sha(path),
  "seed_list":list(SEEDS),"arms":list(ARMS),
  "baseline_frozen":True,"training_updates":False,
  "fit_data_read":False,"publisher_test_read":False,
  "validation_panel_previously_reused":True,
  "signed_graph_diagnostic_gate_met":success,
  "models":all_scores,"contrasts":comparisons,
  "mean_full_accuracy_change_pp_vs_base":statistics.mean(full_effects),
  "runtime_sec":time.monotonic()-start,
  "limitations":"Same previously revisited 128 development VAL proteins, not independent confirmation. Retrospective solved-complex native AA recovery, not experimental binder activity or novelty."
 }
 (ROOT/"v69_frozen_validation_report.json").write_text(json.dumps(report,indent=2)+"\n")
 (ROOT/"v69_frozen_validation_per_complex.json").write_text(json.dumps(per_complex,indent=2)+"\n")
 print("V69_FINAL",json.dumps({"success":success,"vs_base":p["mean_interface_gain_pp"],
 "vs_shuffled":q["mean_interface_gain_pp"],"full_diff":report["mean_full_accuracy_change_pp_vs_base"]},indent=2),flush=True)
if __name__=="__main__":main()
