"""V66 predeclared single-pass frozen-weight evaluator.

Only isolated V65 development VALIDATION (128 examples) and separately saved
checkpoints, no training/optimizer/FIT or publisher TEST. The data panel was
previously observed; analysis is a diagnostic, not a fresh independent holdout.
"""
from pathlib import Path
import sys,hashlib,json,statistics,random,collections,time
import torch
from torch.nn import functional as F

ROOT=Path("/mnt/d/V66_Validation_Only_20261027")
sys.path.insert(0,str(ROOT))
import v65_model_reference as old
import v66_model_definition as fixed

SEEDS=(11,23,37,51)
ARMS=("gatv2","mean","no_graph","old_gatv2","old_mean")
def fingerprint(path):
 h=hashlib.sha256()
 with path.open("rb") as f:
  for b in iter(lambda:f.read(1048576),b""):h.update(b)
 return h.hexdigest()
def avg(a):return sum(a)/len(a)

def bootstrap(rows,left,right,metric):
 groups=collections.defaultdict(list)
 for r in rows:groups[r["family"]].append(r)
 keys=sorted(groups)
 rng=random.Random(20261027)
 sim=[]
 for _ in range(2000):
  sample=[r for z in keys for r in groups[keys[rng.randrange(len(keys))]]]
  sim.append(avg([r[left][metric]-r[right][metric] for r in sample]))
 sim.sort()
 return {"delta":avg([r[left][metric]-r[right][metric] for r in rows]),
         "descriptive_family_cluster_bootstrap95":[sim[49],sim[1949]],
         "family_clusters":len(keys)}

def main():
 t0=time.monotonic()
 torch.set_num_threads(2)
 assert not (ROOT/"fit_fouratom.pt").exists()
 assert not (ROOT/"test_fouratom.pt").exists()
 path=ROOT/"validation_fouratom.pt"
 data=torch.load(path,map_location="cpu",weights_only=False)
 rows=data["examples"]
 assert len(rows)==128 and len({r["id"] for r in rows})==128
 print("V66_VALIDATION_ONLY_COUNT",len(rows),flush=True)
 backbone,alphabet,encoder,decoder=fixed.load_pretrained(ROOT/"pretrained_public",torch.device("cpu"))
 initial=[]
 with torch.inference_mode():
  for i,row in enumerate(rows):
   nt,nb=row["target_n"],row["binder_n"]
   coords=torch.cat((row["target_coords"],row["binder_coords"]))[None]
   mask=torch.ones((1,nt+nb))
   rid=torch.cat((torch.arange(nt),torch.arange(nb)+nt+100))[None]
   chain=torch.cat((torch.ones(nt),torch.full((nb,),2)))[None]
   prev=torch.ones((1,nt+nb),dtype=torch.long)
   prev[0,:nt]=torch.tensor([fixed.CMLM_AA.index(a)+2 for a in row["target_seq"]])
   hidden=encoder(coords,mask,residue_idx=rid,chain_idx=chain)
   logits,_=decoder(prev_tokens=prev,memory=hidden,memory_mask=mask)
   logprior=F.log_softmax(logits[0,nt:,2:22][:,fixed.CMLM_ORDER],dim=-1)
   h=hidden["node_feats"][0]
   initial.append({"id":row["id"],"target_h":h[:nt].cpu().float(),
    "binder_h":h[nt:].cpu().float(),"prior":logprior.cpu()})
   if (i+1)%32==0: print("CACHED_VALIDATION",i+1,flush=True)
 del encoder,decoder

 measurements={}
 per_complex={}
 with torch.inference_mode():
  for seed in SEEDS:
   for arm in ARMS:
    is_old=arm.startswith("old_")
    real_arm=arm.removeprefix("old_")
    is_zero=arm=="no_graph"
    if is_old or is_zero:
     ckpath=ROOT/f"v65_repl_{real_arm}_seed{seed}.pt"
     architecture=old
    else:
     ckpath=ROOT/f"v66_masked_{real_arm}_seed{seed}.pt"
     architecture=fixed
    ck=torch.load(ckpath,weights_only=False,map_location="cpu")
    assert ck["arm"]==real_arm and ck["seed"]==seed and ck["steps"]==3740 and ck["complete_epochs"]==4,ckpath
    if not (is_old or is_zero):
     assert ck["zero_no_neighbor_graph_output"] is True
    net=architecture.GraphESM(backbone,alphabet,real_arm).eval()
    missing,extra=net.load_state_dict(ck["trainable"],strict=False)
    assert not extra and all(k.startswith("backbone.") for k in missing)
    one=[]
    for row,prior in zip(rows,initial):
     native=torch.tensor([fixed.AA.index(a) for a in row["binder_seq"]])
     contact=row["contact_mask"].bool()
     if not bool(contact.any()):raise RuntimeError("Empty contact")
     predlog=net(row,prior,torch.device("cpu"))
     correct=predlog.argmax(-1)==native
     one.append({
       "id":row["id"],"family":row["family"],
       "interface":float(correct[contact].float().mean()),
       "full":float(correct.float().mean()),
       "contact_nll":float(F.nll_loss(predlog[contact].log_softmax(-1),native[contact]))
     })
    k=f"{seed}_{arm}"
    per_complex[k]=one
    measurements[k]={
     "seed":seed,"arm":arm,"ckpt_sha256":fingerprint(ckpath),
     "interface_accuracy":avg([r["interface"] for r in one]),
     "full_accuracy":avg([r["full"] for r in one]),
     "contact_nll":avg([r["contact_nll"] for r in one]),
     "n_complexes":len(one)
    }
    print("EVALUATED",k,"interface%",round(100*measurements[k]["interface_accuracy"],4),flush=True)
    del net

 contrasts={}
 spec=[
    ("gatv2","mean","newGAT_minus_newMean"),
    ("gatv2","no_graph","newGAT_minus_originalNoGraph"),
    ("mean","no_graph","newMean_minus_originalNoGraph"),
    ("gatv2","old_gatv2","newGAT_minus_oldGAT"),
    ("mean","old_mean","newMean_minus_oldMean")
 ]
 for left,right,name in spec:
  by_seed={}
  for seed in SEEDS:
   la=per_complex[f"{seed}_{left}"]
   ra=per_complex[f"{seed}_{right}"]
   aligned=[]
   for a,b in zip(la,ra):
    assert a["id"]==b["id"] and a["family"]==b["family"]
    aligned.append({"family":a["family"],left:a,right:b})
   by_seed[str(seed)]={"interface":bootstrap(aligned,left,right,"interface"),
          "full":bootstrap(aligned,left,right,"full")}
  gains=[100*by_seed[str(seed)]["interface"]["delta"] for seed in SEEDS]
  contrasts[name]={
   "interface_difference_pp_per_seed":gains,
   "mean_interface_difference_pp":statistics.mean(gains),
   "sd_seed_interface_difference_pp":statistics.stdev(gains),
   "positive_seeds":sum(x>0 for x in gains),
   "per_seed_family_bootstrap":by_seed
  }
 gat_vs_mean=contrasts["newGAT_minus_newMean"]
 gat_vs_zero=contrasts["newGAT_minus_originalNoGraph"]
 success=gat_vs_mean["positive_seeds"]>=3 and gat_vs_zero["positive_seeds"]>=3 and gat_vs_mean["mean_interface_difference_pp"]>0 and gat_vs_zero["mean_interface_difference_pp"]>0
 report={
  "status":"V66_PREDECLARED_MASK_DIAGNOSTIC_EVALUATED",
  "validation_count":128,"validation_sha256":fingerprint(path),
  "evaluation_only":True,"fit_dataset_read":False,"publisher_test_read":False,
  "native_backbone_not_de_novo":True,"validation_panel_reused":True,
  "new_gat_specific_criterion_met":success,"seeds":list(SEEDS),
  "per_seed_models":measurements,"predeclared_contrasts":contrasts,
  "elapsed_seconds":time.monotonic()-t0,
  "limitations":"Previously used development validation panel, pretrained overlap unverified, no independent publisher test or binding assay."
 }
 (ROOT/"v66_frozen_validation_report.json").write_text(json.dumps(report,indent=2)+"\n")
 (ROOT/"v66_validation_per_complex.json").write_text(json.dumps(per_complex,indent=2)+"\n")
 print("V66_VALIDATION_COMPLETE","success_gate",success,"gat_minus_mean_pp",gat_vs_mean["mean_interface_difference_pp"],
       "gat_minus_zero_pp",gat_vs_zero["mean_interface_difference_pp"],flush=True)

if __name__=="__main__":main()
