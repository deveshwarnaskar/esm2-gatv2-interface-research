"""V68 pre-frozen validation-only comparison of local-frame GATv2.

No FIT, model updates or original publisher TEST used. This development
VALIDATION panel has previously been inspected, so results are exploratory.
"""
from pathlib import Path
import sys,json,time,statistics,hashlib,collections,random
import torch
from torch.nn import functional as F
ROOT=Path("/mnt/d/V68_Validation_Only_20261028")
sys.path.insert(0,str(ROOT))
import v68_model_definition as repaired
import v66_model_reference as older
import v65_model_reference as reference

SEEDS=(11,23,37,51)
ARMS=("v68_local_gatv2","v66_gatv2","v66_mean","v65_no_graph")
def digest(path):
 h=hashlib.sha256()
 with path.open("rb") as f:
  for chunk in iter(lambda:f.read(1048576),b""):h.update(chunk)
 return h.hexdigest()
def avg(l):return sum(l)/len(l)
def bootstrap(items,left,right,key):
 groups=collections.defaultdict(list)
 for row in items:groups[row["family"]].append(row)
 names=sorted(groups)
 rng=random.Random(20261028)
 sims=[]
 for _ in range(2000):
  sample=[r for _ in names for r in groups[names[rng.randrange(len(names))]]]
  sims.append(avg([row[left][key]-row[right][key] for row in sample]))
 sims.sort()
 return {"difference":avg([r[left][key]-r[right][key] for r in items]),
 "descriptive_family_cluster_CI95":[sims[49],sims[1949]],"families":len(names)}
def main():
 start=time.monotonic()
 torch.set_num_threads(2)
 assert not (ROOT/"fit_fouratom.pt").exists()
 assert not (ROOT/"test_fouratom.pt").exists()
 path=ROOT/"validation_fouratom.pt"
 data=torch.load(path,weights_only=False,map_location="cpu")["examples"]
 assert len(data)==128 and len({r["id"] for r in data})==128
 backbone,alphabet,enc,dec=repaired.load_pretrained(ROOT/"pretrained_public",torch.device("cpu"))
 priors=[]
 with torch.inference_mode():
  for i,row in enumerate(data):
   nt,nb=row["target_n"],row["binder_n"]
   xyz=torch.cat((row["target_coords"],row["binder_coords"]))[None]
   mask=torch.ones((1,nt+nb))
   residue=torch.cat((torch.arange(nt),torch.arange(nb)+nt+100))[None]
   chain=torch.cat((torch.ones(nt),torch.full((nb,),2)))[None]
   prev=torch.ones((1,nt+nb),dtype=torch.long)
   prev[0,:nt]=torch.tensor([repaired.CMLM_AA.index(a)+2 for a in row["target_seq"]])
   hidden=enc(xyz,mask,residue_idx=residue,chain_idx=chain)
   logits,_=dec(prev_tokens=prev,memory=hidden,memory_mask=mask)
   prior=F.log_softmax(logits[0,nt:,2:22][:,repaired.CMLM_ORDER],dim=-1)
   h=hidden["node_feats"][0]
   priors.append({"id":row["id"],"target_h":h[:nt].cpu().float(),
     "binder_h":h[nt:].cpu().float(),"prior":prior.cpu()})
   if (i+1)%32==0:print("VALIDATION_PRETRAINED",i+1,flush=True)
 del enc,dec
 ckpts={}
 details={}
 summaries={}
 for seed in SEEDS:
  for arm in ARMS:
   if arm=="v68_local_gatv2":
    package=repaired;kind="gatv2";ckname=f"v68_local_frame_gatv2_seed{seed}.pt"
   elif arm=="v66_gatv2":
    package=older;kind="gatv2";ckname=f"v66_masked_gatv2_seed{seed}.pt"
   elif arm=="v66_mean":
    package=older;kind="mean";ckname=f"v66_masked_mean_seed{seed}.pt"
   else:
    package=reference;kind="no_graph";ckname=f"v65_repl_no_graph_seed{seed}.pt"
   ckpath=ROOT/ckname
   ck=torch.load(ckpath,weights_only=False,map_location="cpu")
   assert ck["arm"]==kind and ck["seed"]==seed and ck["steps"]==3740 and ck["complete_epochs"]==4
   if arm=="v68_local_gatv2":
    assert ck["edge_frame"]=="binder_N_CA_C_SO3_invariant" and ck["zero_no_neighbor_graph_output"]
   model=package.GraphESM(backbone,alphabet,kind).eval()
   missing,unexpected=model.load_state_dict(ck["trainable"],strict=False)
   assert not unexpected and all(k.startswith("backbone.") for k in missing)
   vals=[]
   with torch.inference_mode():
    for row,features in zip(data,priors):
     truth=torch.tensor([repaired.AA.index(c) for c in row["binder_seq"]])
     contact=row["contact_mask"].bool()
     out=model(row,features,torch.device("cpu"))
     eq=out.argmax(-1)==truth
     vals.append({
       "id":row["id"],"family":row["family"],
       "interface":float(eq[contact].float().mean()),
       "full":float(eq.float().mean()),
       "contact_nll":float(F.nll_loss(out[contact].log_softmax(-1),truth[contact]))
     })
   key=f"{seed}_{arm}"
   ckpts[key]=digest(ckpath)
   details[key]=vals
   summaries[key]={
     "seed":seed,"arm":arm,
     "macro_interface":avg([r["interface"] for r in vals]),
     "macro_full":avg([r["full"] for r in vals]),
     "macro_contact_nll":avg([r["contact_nll"] for r in vals]),
     "checkpoint_sha256":ckpts[key]
   }
   print("VAL_MODEL",key,"INTERFACE_PERCENT",round(summaries[key]["macro_interface"]*100,4),flush=True)
   del model
 contrasts={}
 names=[
   ("v68_local_gatv2","v66_gatv2","local_minus_original_gat"),
   ("v68_local_gatv2","v66_mean","local_minus_mean"),
   ("v68_local_gatv2","v65_no_graph","local_minus_no_graph")
 ]
 for left,right,label in names:
  results={}
  for seed in SEEDS:
   a=details[f"{seed}_{left}"]
   b=details[f"{seed}_{right}"]
   paired=[]
   for u,v in zip(a,b):
    assert u["id"]==v["id"] and u["family"]==v["family"]
    paired.append({"family":u["family"],"left":u,"right":v})
   results[str(seed)]={
     "interface":bootstrap(paired,"left","right","interface"),
     "full":bootstrap(paired,"left","right","full"),
   }
  gains=[100*results[str(seed)]["interface"]["difference"] for seed in SEEDS]
  contrasts[label]={
   "interface_gain_pp_by_seed":gains,
   "mean_interface_gain_pp":statistics.mean(gains),
   "sample_sd_across_seed_pp":statistics.stdev(gains),
   "positive_seeds":sum(g>0 for g in gains),
   "family_cluster":results
  }
 c1=contrasts["local_minus_mean"]
 c2=contrasts["local_minus_no_graph"]
 success=(c1["positive_seeds"]>=3 and c2["positive_seeds"]>=3 and
          c1["mean_interface_gain_pp"]>0 and c2["mean_interface_gain_pp"]>0)
 report={
 "status":"V68_FROZEN_LOCAL_FRAME_VALIDATION_COMPLETE",
 "validation_count":128,"validation_sha256":digest(path),
 "seeds":list(SEEDS),
 "training_used":False,"publisher_test_used":False,
 "validation_panel_reused":True,
 "local_frame_rotation_test_passed_on_FIT":True,
 "predeclared_attention_specific_gate_met":success,
 "models":summaries,"contrasts":contrasts,"runtime_s":time.monotonic()-start,
 "warning":"Reused development validation, not independent publisher test or affinity; solved native complex geometry. Historical V65/V66 failures preserved."
 }
 (ROOT/"v68_local_frame_validation_report.json").write_text(json.dumps(report,indent=2)+"\n")
 (ROOT/"v68_local_frame_per_complex.json").write_text(json.dumps(details,indent=2)+"\n")
 print("V68_FINAL",json.dumps({
   "gate":success,
   "local_minus_mean":c1["mean_interface_gain_pp"],
   "local_minus_no_graph":c2["mean_interface_gain_pp"],
   "local_minus_old_gat":contrasts["local_minus_original_gat"]["mean_interface_gain_pp"]
 },indent=2),flush=True)
if __name__=="__main__":main()
