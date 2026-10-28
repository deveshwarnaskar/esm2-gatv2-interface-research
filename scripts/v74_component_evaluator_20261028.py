"""V74 frozen component inference on 128 development VALIDATION only.

No FIT, final publisher TEST, optimizer, gradients, or updates.
CMLM alone, ESM2 alone all masked (weak standalone reference), and fixed
0.5/0.5 CMLM + ESM2 iterative masked pseudo-context rescore.
"""
from pathlib import Path
import json,hashlib,sys,time,statistics
import torch
from torch.nn import functional as F

ROOT=Path("/mnt/d/V74_Validation_Only_20261028")
sys.path.insert(0,str(ROOT))
import v65_model_reference as v
N_MASK_GROUPS=5
ALPHA=0.5
AA=v.AA
def sha(path):
 h=hashlib.sha256()
 with path.open("rb") as f:
  for b in iter(lambda:f.read(1048576),b""):h.update(b)
 return h.hexdigest()
def metrics(scores,row):
 target=torch.tensor([AA.index(c) for c in row["binder_seq"]])
 contact=row["contact_mask"].bool()
 assert scores.shape==(len(target),20) and bool(contact.any())
 assert torch.isfinite(scores).all()
 predicted=scores.argmax(-1)
 log_probs=F.log_softmax(scores,dim=-1)
 hits=predicted==target
 return {
   "full":float(hits.float().mean()),
   "interface":float(hits[contact].float().mean()),
   "contact_nll":float(F.nll_loss(log_probs[contact],target[contact])),
 }
def mean(records,key):return statistics.mean(r[key] for r in records)
def main():
 start=time.monotonic()
 torch.set_num_threads(3)
 assert not (ROOT/"fit_fouratom.pt").exists()
 assert not (ROOT/"test_fouratom.pt").exists()
 data=ROOT/"validation_fouratom.pt"
 rows=torch.load(data,map_location="cpu",weights_only=False)["examples"]
 assert len(rows)==128 and len({r["id"] for r in rows})==128
 esm,alphabet,enc,dec=v.load_pretrained(ROOT/"pretrained_public",torch.device("cpu"))
 esm.requires_grad_(False).eval()
 enc.requires_grad_(False).eval()
 dec.requires_grad_(False).eval()
 aa_vocab_ids=torch.tensor([alphabet.get_idx(a) for a in AA],dtype=torch.long)
 assert len(set(aa_vocab_ids.tolist()))==20 and alphabet.mask_idx is not None
 print("V74_BEGIN","val",len(rows),"ESM",esm.__class__.__name__,"AA",AA,flush=True)
 experiments=("cmlm_only","esm2_all_masked_only","esm2_CMLM_guess_masked_context",
              "cmlm_plus_esm2_fixed_half")
 output={name:[] for name in experiments}
 details=[]
 with torch.inference_mode():
  for i,row in enumerate(rows):
   nt,nb=row["target_n"],row["binder_n"]
   assert nb>0 and len(row["binder_seq"])==nb
   coords=torch.cat((row["target_coords"],row["binder_coords"])).unsqueeze(0)
   cmask=torch.ones((1,nt+nb))
   rid=torch.cat((torch.arange(nt),torch.arange(nb)+nt+100))[None]
   chains=torch.cat((torch.ones(nt),torch.full((nb,),2)))[None]
   prev=torch.ones((1,nt+nb),dtype=torch.long)
   prev[0,:nt]=torch.tensor([v.CMLM_AA.index(a)+2 for a in row["target_seq"]])
   mem=enc(coords,cmask,residue_idx=rid,chain_idx=chains)
   logits,_=dec(prev_tokens=prev,memory=mem,memory_mask=cmask)
   cmlm=F.log_softmax(logits[0,nt:,2:22][:,v.CMLM_ORDER],dim=-1)
   assert cmlm.shape==(nb,20)
   # Strict standalone ESM2: binder length only, never sees true binder/target identities.
   allmask=torch.full((1,nb+2),alphabet.mask_idx,dtype=torch.long)
   allmask[0,0]=alphabet.cls_idx
   allmask[0,-1]=alphabet.eos_idx
   esm_result=esm(allmask)["logits"][0,1:-1][:,aa_vocab_ids]
   esm_only=F.log_softmax(esm_result,dim=-1)
   # Fixed five non-overlapping sets. Every residue is masked when scored.
   guessed_aa=cmlm.argmax(-1)
   guess_toks=aa_vocab_ids[guessed_aa]
   contextual=torch.empty_like(cmlm)
   seen=torch.zeros((nb,),dtype=torch.bool)
   for group in range(N_MASK_GROUPS):
    subset=torch.arange(group,nb,N_MASK_GROUPS)
    if len(subset)==0:continue
    assert not seen[subset].any()
    seen[subset]=True
    token_seq=torch.cat((torch.tensor([alphabet.cls_idx]),guess_toks,torch.tensor([alphabet.eos_idx])))[None].clone()
    token_seq[0,subset+1]=alphabet.mask_idx
    esm_mask_logits=esm(token_seq)["logits"][0,subset+1][:,aa_vocab_ids]
    contextual[subset]=F.log_softmax(esm_mask_logits,dim=-1)
   assert seen.all()
   fused=(1-ALPHA)*cmlm + ALPHA*contextual
   values={
     "cmlm_only":cmlm,
     "esm2_all_masked_only":esm_only,
     "esm2_CMLM_guess_masked_context":contextual,
     "cmlm_plus_esm2_fixed_half":fused,
   }
   indiv={"id":row["id"],"family":row["family"],"binder_n":nb,
      "contact_count":int(row["contact_mask"].sum())}
   for key,score in values.items():
    q=metrics(score,row)
    output[key].append(q)
    indiv[key]=q
   details.append(indiv)
   if (i+1)%8==0:
    print("V74_EVAL_PROGRESS",i+1,"elapsed",round(time.monotonic()-start,1),flush=True)
 summary={key:{
   "macro_interface_percent":100*mean(items,"interface"),
   "macro_full_percent":100*mean(items,"full"),
   "macro_contact_nll":mean(items,"contact_nll"),
   "n_complexes":len(items)
 } for key,items in output.items()}
 reference=ROOT/"expected_v65_validation_accuracy.json"
 if reference.is_file():
  prior=json.loads(reference.read_text())["accuracy"]["cmlm"]
  assert abs(summary["cmlm_only"]["macro_interface_percent"]-prior["interface_accuracy_pct"])<1e-5
  assert abs(summary["cmlm_only"]["macro_full_percent"]-prior["full_accuracy_pct"])<1e-5
  print("V74_CMLM_HISTORICAL_MATCH",flush=True)
 report={
  "status":"V74_FROZEN_COMPONENT_DIAGNOSTIC_COMPLETE",
  "validation_count":128,
  "validation_sha256":sha(data),
  "esm2_checkpoint_sha256":sha(ROOT/"pretrained_public/esm2_t6_8M_UR50D.pt"),
  "proteinmpnn_cmlm_checkpoint_sha256":sha(ROOT/"pretrained_public/proteinmpnn_cmlm.ckpt"),
  "predefined_mask_groups":N_MASK_GROUPS,
  "predefined_fusion_weight":ALPHA,
  "model_weights_updated":False,"fit_data_read":False,
  "publisher_final_test_read":False,
  "native_binder_tokens_used_in_prediction":False,
  "same_previously_visited_development_validation":True,
  "method_notes":{
   "cmlm_only":"structural antigen-conditioned pretrained CMLM, binder tokens all masked",
   "esm2_all_masked_only":"only binder length, ALL positions masked; no antigen/geometry/context; deliberately weak and not comparable to inverse folding",
   "esm2_CMLM_guess_masked_context":"ESM2 scores CMLM argmax binder pseudo-sequence with every scored position masked, five deterministic groups; not independent of CMLM",
   "cmlm_plus_esm2_fixed_half":"frozen 50% CMLM log scores + frozen 50% masked-context ESM2 log scores; no trained adapter/head, fixed in advance",
  },
  "scores":summary,"seconds":time.monotonic()-start,
  "limitations":"Panel previously used many times, not independent. ESM2 standalone has no target-specific information and should not be compared as equivalent baseline. Untrained fusion is not the same architecture as trained structural correction."
 }
 (ROOT/"v74_frozen_component_results.json").write_text(json.dumps(report,indent=2)+"\n")
 (ROOT/"v74_component_per_complex.json").write_text(json.dumps(details,indent=2)+"\n")
 print("V74_COMPONENTS_DONE",json.dumps(summary,indent=2),flush=True)
if __name__=="__main__":main()
