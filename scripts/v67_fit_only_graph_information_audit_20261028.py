"""V67 preregistered FIT-only frozen-model graph-information audit.

NO VALIDATION OR PUBLISHER TEST INPUTS. NO MODEL TRAINING.
See docs/V67_FROZEN_AUDIT_PROTOCOL_20261028.md committed before execution.
"""
from pathlib import Path
import hashlib,json,time,statistics,random,types,sys,collections
import torch
from torch.nn import functional as F
B=Path("/mnt/d/V65_Kaggle_Pilot_20261027")
O=Path("/mnt/d/V67_Fit_Only_Graph_Audit_20261028")
O.mkdir(parents=True,exist_ok=True)
sys.path.insert(0,str(B))
import v66_train_fit_only as v66
import v65_train_replicates_fit_only as v65

SEEDS=(11,23,37,51)
ARMS=("gatv2","mean")
N=128
SALT="v67-20261028:"
def digest(p):
 h=hashlib.sha256()
 with p.open("rb") as f:
  for chunk in iter(lambda:f.read(1048576),b""):h.update(chunk)
 return h.hexdigest()
def avg(x):return sum(x)/len(x)
def evaluate_logits(logits,row):
 truth=torch.tensor([v66.AA.index(c) for c in row["binder_seq"]],dtype=torch.long)
 contact=row["contact_mask"].bool()
 assert len(truth)==logits.shape[0] and bool(contact.any())
 isright=logits.argmax(-1)==truth
 return {
  "full":float(isright.float().mean()),
  "interface":float(isright[contact].float().mean()),
  "contact_nll":float(F.nll_loss(logits[contact].log_softmax(-1),truth[contact]))
 }
def model_with_checkpoint(backbone,alphabet,kind,seed,is_v66):
 model=(v66 if is_v66 else v65).GraphESM(backbone,alphabet,kind)
 fn=(f"v66_masked_{kind}_seed{seed}.pt" if is_v66 else f"v65_repl_{kind}_seed{seed}.pt")
 p=(B/"kaggle_v66_completed_output" if is_v66 else B/"kaggle_replicate_completed_output")/fn
 ck=torch.load(p,weights_only=False,map_location="cpu")
 assert ck["seed"]==seed and ck["arm"]==kind and ck["steps"]==3740 and ck["complete_epochs"]==4
 missing,unexpected=model.load_state_dict(ck["trainable"],strict=False)
 assert not unexpected and all(s.startswith("backbone.") for s in missing)
 assert (not is_v66) or ck["zero_no_neighbor_graph_output"]
 return model.eval(),digest(p)

def seed_for_perm(seed,example_id):
 h=hashlib.sha256((f"V67:{seed}:{example_id}").encode()).hexdigest()
 return int(h[:14],16)

def main():
 t0=time.monotonic()
 torch.set_num_threads(2)
 fit_path=B/"smoke_assets/fit_fouratom.pt"
 feature_path=B/"kaggle_completed_v4_output/v65_cmlm_features_fit.pt"
 data=torch.load(fit_path,weights_only=False,map_location="cpu")["examples"]
 packed=torch.load(feature_path,weights_only=False,map_location="cpu")
 assert packed["fit_count"]==935 and len(data)==935
 cached={x["id"]:x for x in packed["cmlm"]}
 assert set(r["id"] for r in data)==set(cached)
 selection=sorted(data,key=lambda r:hashlib.sha256((SALT+r["id"]).encode()).digest())[:N]
 assert len(selection)==N and len({r["id"] for r in selection})==N
 print("V67_FIT_ONLY_SAMPLE",len(selection),"ALL_FIT",len(data),flush=True)
 for row in selection:
  prior=cached[row["id"]]
  assert row["binder_n"]==len(prior["binder_h"]) and row["target_n"]==len(prior["target_h"])
  assert row["binder_n"]==len(prior["prior"])
 checkpoint_meta={}
 output={}
 baseline={}
 # Read only official pretrained ESM2 (frozen). CMLM outputs already generated
 # solely from FIT, excluding native binder tokens at initialization.
 backbone,alpha,e,d=v66.load_pretrained(B/"smoke_assets",torch.device("cpu"))
 del e,d
 for row in selection:
  baseline[row["id"]]={
   "id":row["id"],"family":row["family"],
   "cmlm":evaluate_logits(cached[row["id"]]["prior"],row)
  }
 for seed in SEEDS:
  for arm in ARMS+("no_graph",):
   is_v66=arm!="no_graph"
   model,cksha=model_with_checkpoint(backbone,alpha,arm,seed,is_v66)
   name=f"{seed}_{arm}"
   checkpoint_meta[name]=cksha
   records=[]
   modes=("intact","graph_zero","target_node_shuffled") if is_v66 else ("intact",)
   with torch.inference_mode():
    for idx,row in enumerate(selection):
     feat=cached[row["id"]]
     one={"id":row["id"],"family":row["family"],"target_n":row["target_n"],"binder_n":row["binder_n"],
         "contact_residues":int(row["contact_mask"].sum().item()),
         "edge_count":int(row["edge_index"].shape[1])}
     preserved=model.graph.forward
     for mode in modes:
      if mode=="graph_zero":
       # Intervention changes ONLY graph output; trained residual head untouched
       model.graph.forward=types.MethodType(
         lambda self,target,binder,edges,coords_t,coords_b:torch.zeros_like(binder),
         model.graph
       )
       feature=feat
      elif mode=="target_node_shuffled":
       model.graph.forward=preserved
       g=torch.Generator(device="cpu").manual_seed(seed_for_perm(seed,row["id"]))
       perm=torch.randperm(len(feat["target_h"]),generator=g)
       if len(perm)>1 and bool((perm==torch.arange(len(perm))).all()):
        perm=perm.roll(1)
       feature=dict(feat,target_h=feat["target_h"][perm])
      else:
       model.graph.forward=preserved
       feature=feat
      logits=model(row,feature,torch.device("cpu"))
      one[mode]=evaluate_logits(logits,row)
      if mode!="intact":
       # Keep outputs to check the intervention is not accidentally inert.
       one[mode]["l1_probability_shift_vs_intact"]=float(
         (F.softmax(logits,-1)-F.softmax(original_logits,-1)).abs().mean())
      else:original_logits=logits.clone()
     model.graph.forward=preserved
     records.append(one)
     if (idx+1)%32==0:print("FIT_MODEL_PROGRESS",name,idx+1,round(time.monotonic()-t0,1),flush=True)
   output[name]=records
   del model
 metrics={}
 for kind,rows in output.items():
  measures={}
  modes=[k for k in ("intact","graph_zero","target_node_shuffled") if k in rows[0]]
  for mode in modes:
   measures[mode]={m:avg([r[mode][m] for r in rows])
     for m in ("full","interface","contact_nll")}
   if mode!="intact":
    measures[mode]["prediction_l1_probability_shift_from_intact"]=avg(
       [r[mode]["l1_probability_shift_vs_intact"] for r in rows])
    for m in ("interface","full","contact_nll"):
     diffs=[r["intact"][m]-r[mode][m] for r in rows]
     measures[mode]["intact_minus_"+mode+"_"+m]=avg(diffs)
     measures[mode]["intact_better_complexes_"+m]=sum(x>0 for x in diffs)
  metrics[kind]=measures
 cmlm={m:avg([r["cmlm"][m] for r in baseline.values()]) for m in ("full","interface","contact_nll")}
 summary={
  "status":"V67_FIT_ONLY_DIAGNOSTIC_COMPLETED",
  "scope":"FROZEN checkpoints on FIT only; not development validation or original publisher test",
  "fit_count":935,"sampled_fit_complexes":N,
  "fit_sha256":digest(fit_path),"fit_cmlm_feature_sha256":digest(feature_path),
  "selection":"first 128 sorted by SHA256('v67-20261028:'+id)",
  "frozen_CMLM_macro":cmlm,
  "model_checkpoint_sha256":checkpoint_meta,
  "metrics":metrics,
  "model_weights_updated":False,
  "validation_accessed":False,"publisher_test_accessed":False,
  "caution":"Post-fit on FIT data, not unbiased generalization. Graph-zero is an out-of-distribution intervention to a graph-trained head; target-node-shuffle is not physical target mutation. CMLM already encodes complex backbone.",
  "runtime_s":time.monotonic()-t0,
 }
 (O/"v67_fit_only_summary.json").write_text(json.dumps(summary,indent=2)+"\n")
 (O/"v67_fit_only_per_complex.json").write_text(json.dumps(output,indent=2)+"\n")
 (O/"v67_fit_only_cmlm_baseline.json").write_text(json.dumps(baseline,indent=2)+"\n")
 print("V67_FINAL",json.dumps({
  "runtime_s":summary["runtime_s"],
  "frozen_cmlm":summary["frozen_CMLM_macro"],
  "measurements":{key:{k:{metric:round(d.get(metric,0),5) for metric in ("interface","intact_minus_"+k+"_interface","prediction_l1_probability_shift_from_intact")}
                              for k,d in val.items()}
                  for key,val in metrics.items()}
 },indent=2),flush=True)

if __name__=="__main__":main()
