"""FIT-only V68 SO(3) invariance diagnostic for V66 trained adapters.

Original CMLM cache is frozen, only the raw geometry passed to CrossGraph is
rigidly rotated. Does not read validation, publisher test, or train model.
"""
from pathlib import Path
import sys,hashlib,json,time,statistics
import torch
from torch.nn import functional as F
B=Path("/mnt/d/V65_Kaggle_Pilot_20261027")
O=Path("/mnt/d/V68_FIT_Only_Rotation_Audit_20261028")
O.mkdir(parents=True,exist_ok=True)
sys.path.insert(0,str(B))
import v66_train_fit_only as v66
import v65_train_replicates_fit_only as v65

SEEDS=(11,23,37,51)
ARMS=("gatv2","mean")
N=64
def sha(p):
 h=hashlib.sha256()
 with p.open("rb") as f:
  for part in iter(lambda:f.read(1048576),b""):h.update(part)
 return h.hexdigest()
def deterministic_rotation(seed,id,trial):
 key=f"v68so3-{seed}-{id}-{trial}".encode()
 n=int(hashlib.sha256(key).hexdigest()[:15],16)
 g=torch.Generator(device="cpu").manual_seed(n)
 M=torch.randn((3,3),generator=g)
 q,r=torch.linalg.qr(M)
 sign=torch.sign(torch.diag(r))
 sign[sign==0]=1
 q=q@torch.diag(sign)
 if torch.det(q)<0:q[:,-1]*=-1
 assert abs(float(torch.det(q))-1)<1e-5
 return q
def fit_metrics(pred,row):
 true=torch.tensor([v66.AA.index(a) for a in row["binder_seq"]],dtype=torch.long)
 contact=row["contact_mask"].bool()
 eq=pred.argmax(-1)==true
 return {"interface":float(eq[contact].float().mean()),
         "full":float(eq.float().mean())}
def main():
 start=time.monotonic()
 torch.set_num_threads(2)
 dataset=B/"smoke_assets/fit_fouratom.pt"
 featsfile=B/"kaggle_completed_v4_output/v65_cmlm_features_fit.pt"
 fit=torch.load(dataset,weights_only=False,map_location="cpu")["examples"]
 featurepack=torch.load(featsfile,weights_only=False,map_location="cpu")
 assert len(fit)==935 and featurepack["fit_count"]==935
 features={f["id"]:f for f in featurepack["cmlm"]}
 chosen=sorted(fit,key=lambda row:hashlib.sha256(("v68-rot-20261028:"+row["id"]).encode()).digest())[:N]
 assert len(chosen)==N and all(x["id"] in features for x in chosen)
 backbone,alphabet,encoder,decoder=v66.load_pretrained(B/"smoke_assets",torch.device("cpu"))
 del encoder,decoder
 outcomes={}
 for seed,arm in [(s,a) for s in SEEDS for a in ARMS]+[(11,"no_graph")]:
  original=arm=="no_graph"
  source=(B/"kaggle_replicate_completed_output" if original else B/"kaggle_v66_completed_output")
  name=(f"v65_repl_no_graph_seed{seed}.pt" if original else f"v66_masked_{arm}_seed{seed}.pt")
  ckpath=source/name
  ck=torch.load(ckpath,map_location="cpu",weights_only=False)
  assert ck["arm"]==arm and ck["seed"]==seed and ck["steps"]==3740
  model=(v65 if original else v66).GraphESM(backbone,alphabet,arm).eval()
  missing,extra=model.load_state_dict(ck["trainable"],strict=False)
  assert not extra and all(k.startswith("backbone.") for k in missing)
  rowstats=[]
  with torch.inference_mode():
   for i,row in enumerate(chosen):
    feature=features[row["id"]]
    original_logits=model(row,feature,torch.device("cpu"))
    tar=feature["target_h"].float()
    binder=feature["binder_h"].float()
    original_graph=model.graph(tar,binder,row["edge_index"],row["target_coords"],row["binder_coords"])
    mask=row["contact_mask"].bool()
    for trial in (0,1):
     R=deterministic_rotation(seed,row["id"],trial)
     rotated=dict(row,target_coords=row["target_coords"]@R.T,
                  binder_coords=row["binder_coords"]@R.T)
     assert torch.allclose(torch.linalg.vector_norm(
       row["target_coords"][row["edge_index"][0],1]-row["binder_coords"][row["edge_index"][1],1],dim=-1),
       torch.linalg.vector_norm(rotated["target_coords"][row["edge_index"][0],1]-
                    rotated["binder_coords"][row["edge_index"][1],1],dim=-1),rtol=1e-5,atol=1e-5)
     rotated_logits=model(rotated,feature,torch.device("cpu"))
     rotated_graph=model.graph(tar,binder,row["edge_index"],rotated["target_coords"],rotated["binder_coords"])
     rowstats.append({
      "id":row["id"],"family":row["family"],"trial":trial,
      "graph_mean_l1":float((original_graph-rotated_graph).abs().mean()),
      "logit_mean_l1":float((original_logits-rotated_logits).abs().mean()),
      "prob_mean_l1":float((original_logits.softmax(-1)-rotated_logits.softmax(-1)).abs().mean()),
      "fraction_native_residue_predictions_changed":float((original_logits.argmax(-1)!=rotated_logits.argmax(-1)).float().mean()),
      "fraction_interface_predictions_changed":float((original_logits[mask].argmax(-1)!=rotated_logits[mask].argmax(-1)).float().mean()),
      "baseline":fit_metrics(original_logits,row),
      "rotated":fit_metrics(rotated_logits,row)
     })
    if (i+1)%16==0:print("FIT_ROTATION_PROGRESS",seed,arm,i+1,"TIME",round(time.monotonic()-start,1),flush=True)
  summary={k:statistics.mean(r[k] for r in rowstats) for k in ("graph_mean_l1","logit_mean_l1","prob_mean_l1",
     "fraction_native_residue_predictions_changed","fraction_interface_predictions_changed")}
  summary["baseline_fit_interface_accuracy"]=statistics.mean(r["baseline"]["interface"] for r in rowstats)
  summary["rotated_fit_interface_accuracy"]=statistics.mean(r["rotated"]["interface"] for r in rowstats)
  summary["n_fit_structures"]=N
  summary["n_rotations_per_structure"]=2
  summary["model_sha256"]=sha(ckpath)
  outcomes[f"{seed}_{arm}"]={"summary":summary,"per_rotation":rowstats}
  print("SUMMARY",seed,arm,json.dumps(summary),flush=True)
  del model
 # Controls must be mathematically rotation-invariant in this implementation.
 for arm in ("mean","no_graph"):
  for seed in ([11] if arm=="no_graph" else SEEDS):
   info=outcomes[f"{seed}_{arm}"]["summary"]
   assert info["graph_mean_l1"]<1e-6
   assert info["prob_mean_l1"]<1e-7
 results={
  "status":"V68_FIT_ONLY_SO3_AUDIT_FINISHED",
  "fit_sha256":sha(dataset),"fit_cmlm_cache_sha256":sha(featsfile),
  "n_fit_structures":N,"rotations_per_structure":2,
  "seed_list":list(SEEDS),"publisher_test_read":False,"validation_read":False,"weights_updated":False,
  "model_metrics":{k:v["summary"] for k,v in outcomes.items()},
  "note":"Conditional frozen pretrained FIT embeddings: tests graph dependence on arbitrary Cartesian frame. Prior CMLM outputs fixed; no actual rotated external models or physicochemical binder improvement.",
  "seconds":time.monotonic()-start
 }
 (O/"v68_rotation_summary.json").write_text(json.dumps(results,indent=2)+"\n")
 (O/"v68_rotation_per_complex.json").write_text(json.dumps(outcomes,indent=2)+"\n")
 print("V68_ROTATION_AUDIT_DONE",json.dumps({k:v["summary"]["prob_mean_l1"] for k,v in outcomes.items()},indent=2),flush=True)
if __name__=="__main__":main()
