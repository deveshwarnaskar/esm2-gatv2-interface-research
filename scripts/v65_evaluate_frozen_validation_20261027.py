"""V65 validation-only evaluation. No fit/test data is present or read.

Computes full and contact-native AA sequence recovery for frozen
pretrained CMLM and two frozen trained adapters. One-pass decoding mirrors
the exact V65 trained GraphESM forward method. Not binding-affinity metrics.

No gradient updates, optimizer, hyperparameter selection, or retraining.
"""
import os,sys,json,time,hashlib,collections,random,pathlib
import torch
import torch.nn.functional as F
BASE=pathlib.Path("/mnt/d/V65_Validation_Only_20261027")
sys.path.insert(0,str(BASE))
import v65_model_definition as v65

def digest(p):
 h=hashlib.sha256()
 with open(p,"rb") as f:
  for b in iter(lambda:f.read(1048576),b""):h.update(b)
 return h.hexdigest()

def mean(a):return sum(a)/len(a)
def metrics(rows,which):
 full=[r[which]["full"] for r in rows]
 contact=[r[which]["contact"] for r in rows]
 nll=[r[which]["nll"] for r in rows]
 return {
  "full_macro_accuracy":mean(full),
  "contact_macro_accuracy":mean(contact),
  "full_micro_accuracy":sum(r[which]["correct_full"] for r in rows)/sum(r["binder_n"] for r in rows),
  "contact_micro_accuracy":sum(r[which]["correct_contact"] for r in rows)/sum(r["contacts"] for r in rows),
  "full_nll_macro":mean(nll),
  "full_accuracy_pct":100*mean(full),
  "interface_accuracy_pct":100*mean(contact),
  "n_complexes":len(rows),
 }
def ci_family(rows,a,b,what):
 groups=collections.defaultdict(list)
 for r in rows:groups[r["family"]].append(r)
 fam=list(groups)
 rng=random.Random(20261027)
 draw=[]
 for _ in range(2000):
  replicate=[]
  for i in range(len(fam)):
   replicate+=groups[fam[rng.randrange(len(fam))]]
  draw.append(mean([r[a][what]-r[b][what] for r in replicate]))
 draw.sort()
 actual=mean([r[a][what]-r[b][what] for r in rows])
 return {"difference":actual,"ci95":[draw[49],draw[1949]],"n_clusters":len(groups)}
def main():
 start=time.monotonic()
 torch.set_num_threads(2)
 device=torch.device("cpu")
 valpath=BASE/"validation_fouratom.pt"
 dataset=torch.load(valpath,map_location="cpu",weights_only=False)
 rows=dataset["examples"]
 assert len(rows)==128
 assert all(r["binder_n"]==len(r["binder_seq"]) for r in rows)
 assert len({r["id"] for r in rows})==128
 assert all(r["contact_mask"].any().item() for r in rows)
 print("VALIDATION_SPLIT_SEPARATE_128",flush=True)
 backbone,alphabet,encoder,decoder=v65.load_pretrained(BASE/"pretrained_public",device)
 print("PRETRAINED_SOURCE_LOADED",round(time.monotonic()-start,1),flush=True)
 # CMLM encoding uses visible target AA, masked ALL binder AA.
 # No validation binder-native sequence enters either pretrained decoder.
 prior=[]
 with torch.inference_mode():
  for i,r in enumerate(rows):
   nt,nb=r["target_n"],r["binder_n"]
   x=torch.cat((r["target_coords"],r["binder_coords"]),dim=0)[None]
   mask=torch.ones((1,nt+nb))
   rid=torch.cat((torch.arange(nt),torch.arange(nb)+nt+100))[None]
   ch=torch.cat((torch.ones(nt),torch.full((nb,),2)))[None]
   tokens=torch.ones((1,nt+nb),dtype=torch.long)
   tokens[0,:nt]=torch.tensor([v65.CMLM_AA.index(a)+2 for a in r["target_seq"]])
   out=encoder(x,mask,residue_idx=rid,chain_idx=ch)
   logits,_=decoder(prev_tokens=tokens,memory=out,memory_mask=mask)
   lp=F.log_softmax(logits[0,nt:,2:22][:,v65.CMLM_ORDER],dim=-1)
   h=out["node_feats"][0]
   prior.append({"id":r["id"],"prior":lp.cpu(),
        "target_h":h[:nt].cpu().float(),"binder_h":h[nt:].cpu().float()})
   if (i+1)%32==0:
    print("VALIDATION_CMLM_CACHED",i+1,round(time.monotonic()-start,1),flush=True)
 del encoder,decoder
 model={}
 ck_meta={}
 for arm in ("mean","gatv2"):
  ckpath=BASE/f"v65_{arm}_seed7.pt"
  ck=torch.load(ckpath,map_location="cpu",weights_only=False)
  if ck["arm"]!=arm or ck["steps"]!=3740:
   raise ValueError("Checkpoint arm/training schedule mismatch")
  net=v65.GraphESM(backbone,alphabet,arm)
  missing,unex=net.load_state_dict(ck["trainable"],strict=False)
  if unex or not missing or any(not k.startswith("backbone.") for k in missing):
   raise RuntimeError("Unsafe model state mismatch: missing="+str(missing)+", extra="+str(unex))
  net.eval()
  model[arm]=net
  ck_meta[arm]={"sha256":digest(ckpath),"steps":ck["steps"],"completed_epochs":ck["complete_epochs"]}
 print("MODEL_WEIGHTS_FROZEN_VERIFIED",flush=True)
 results=[]
 with torch.inference_mode():
  for i,(r,feat) in enumerate(zip(rows,prior)):
   native=torch.tensor([v65.AA.index(a) for a in r["binder_seq"]])
   iface=r["contact_mask"].bool()
   one={"id":r["id"],"family":r["family"],"binder_n":len(native),"contacts":int(iface.sum())}
   for arm in ("cmlm","mean","gatv2"):
    logits=feat["prior"] if arm=="cmlm" else model[arm](r,feat,device)
    pred=logits.argmax(-1)
    correct=(pred==native)
    one[arm]={
     "full":correct.float().mean().item(),
     "contact":correct[iface].float().mean().item(),
     "nll":F.nll_loss(logits.log_softmax(-1),native).item(),
     "correct_full":int(correct.sum()),
     "correct_contact":int(correct[iface].sum()),
    }
   results.append(one)
   if (i+1)%16==0:
    print("VALIDATION_EVALUATED",i+1,round(time.monotonic()-start,1),flush=True)
 summary={
  "status":"VALIDATION_COMPLETED_FROZEN_MODELS_SINGLE_SEED",
  "task":"VHH resolved-structure one-pass native-sequence recovery, not affinity",
  "test_accessed":False,"training_accessed":False,
  "validation_qualified":len(results),
  "validation_fouratom_sha256":digest(valpath),
  "model_checkpoints":ck_meta,
  "accuracy":{arm:metrics(results,arm) for arm in ("cmlm","mean","gatv2")},
  "family_cluster_bootstrap":{
    "gat_minus_mean_interface":ci_family(results,"gatv2","mean","contact"),
    "gat_minus_cmlm_interface":ci_family(results,"gatv2","cmlm","contact"),
    "mean_minus_cmlm_interface":ci_family(results,"mean","cmlm","contact"),
    "gat_minus_mean_full":ci_family(results,"gatv2","mean","full"),
  },
  "caution":"One seed, validation only. No sealed test analysis, no experimental binding evidence.",
  "time_seconds":time.monotonic()-start,
 }
 (BASE/"validation_accuracy_report.json").write_text(json.dumps(summary,indent=2)+"\n")
 (BASE/"validation_per_complex.json").write_text(json.dumps(results,indent=2)+"\n")
 print("FINAL_VALIDATION_RESULT",json.dumps(summary,indent=1),flush=True)
if __name__=="__main__":
 main()

