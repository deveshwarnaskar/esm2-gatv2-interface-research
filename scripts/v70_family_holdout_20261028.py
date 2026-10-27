"""V65 blinded research PILOT: pretrained CMLM + frozen ESM2 8M + trainable graph adapter.
TRAIN-ONLY run. This module has zero support for reading publisher TEST or
VALIDATION. The train zip integrity is checked externally.
"""
import os,sys,torch,random,time,json,math,pathlib,hashlib,zipfile
from torch import nn
from torch.nn import functional as F
import numpy as np

AA="ACDEFGHIKLMNPQRSTVWY"
CMLM_AA="ARNDCQEGHILKMFPSTWYV"
CMLM_ORDER=[CMLM_AA.index(a) for a in AA]
def set_seed(n):
 random.seed(n);np.random.seed(n);torch.manual_seed(n);torch.cuda.manual_seed_all(n)

def load_pretrained(asset_root,device):
 sys.path.insert(0,str(asset_root))
 import esm
 from byprot.encoder import MPNNEncoder
 from byprot.decoder import MPNNSequenceDecoder
 import argparse
 # Kaggle PyTorch >=2.6 uses weights_only=True by default. Official ESM-2
 # checkpoint includes an argparse.Namespace of model hyperparameters.
 # Allowlist this trusted, verified class rather than disabling safe loading.
 torch.serialization.add_safe_globals([argparse.Namespace])
 model,alphabet=esm.pretrained.load_model_and_alphabet_local(
     str(asset_root/"esm2_t6_8M_UR50D.pt"))
 model=model.to(device).requires_grad_(False).eval()
 checkpoint=torch.load(asset_root/"proteinmpnn_cmlm.ckpt",map_location="cpu",weights_only=False)
 weights=checkpoint["state_dict"]
 e=MPNNEncoder(node_features=128,edge_features=128,hidden_dim=128,
               num_encoder_layers=3,k_neighbors=48,augment_eps=0.,dropout=0.)
 e.load_state_dict({k.removeprefix("model.encoder."):v for k,v in weights.items()
                    if k.startswith("model.encoder.")},strict=True)
 d=MPNNSequenceDecoder(n_vocab=22,d_model=128,n_layers=3,dropout=0.,
                 random_decoding_order=True,nar=True,crf=False)
 d.load_state_dict({k.removeprefix("model.decoder."):v for k,v in weights.items()
                    if k.startswith("model.decoder.")},strict=True)
 e=e.to(device).eval().requires_grad_(False)
 d=d.to(device).eval().requires_grad_(False)
 return model,alphabet,e,d

@torch.no_grad()
def cache_cmlm(examples,encoder,decoder,device,output,stop_at):
 # Feature cache is derived ONLY from FIT data. Binder AA unknown in
 # pretrained CMLM decoder; structural coordinates are known for inverse folding.
 result=[];t=time.monotonic()
 for i,row in enumerate(examples):
  if time.monotonic()>=stop_at-120:
   print("CMLM_CACHE_INTERRUPTED_BUDGET",i,flush=True)
   break
  nt=row["target_n"];nb=row["binder_n"]
  x=torch.cat((row["target_coords"],row["binder_coords"])).unsqueeze(0).to(device)
  mask=torch.ones((1,nt+nb),device=device)
  rid=torch.cat((torch.arange(nt,device=device),
             torch.arange(nb,device=device)+nt+100)).unsqueeze(0)
  chains=torch.cat((torch.ones(nt,device=device),
           torch.full((nb,),2,device=device))).unsqueeze(0)
  previous=torch.ones((1,nt+nb),device=device,dtype=torch.long)
  previous[0,:nt]=torch.tensor([CMLM_AA.index(a)+2 for a in row["target_seq"]],
                              device=device,dtype=torch.long)
  out=encoder(x,mask,residue_idx=rid,chain_idx=chains)
  logits,feats=decoder(prev_tokens=previous,memory=out,memory_mask=mask)
  prior=logits[0,nt:,2:22][:,CMLM_ORDER]
  prior=F.log_softmax(prior,dim=-1).cpu().to(torch.float32)
  features=out["node_feats"][0]
  result.append({"id":row["id"],"prior":prior,
      "target_h":features[:nt].cpu().to(torch.float16),
      "binder_h":features[nt:].cpu().to(torch.float16)})
  if (i+1)%80==0:
   print(json.dumps({"phase":"frozen_pretrained_cache","done":i+1,"total":len(examples),
      "elapsed_sec":round(time.monotonic()-t,1)}),flush=True)
 if len(result)!=len(examples):
  raise RuntimeError("Unable to cache all FIT examples within budget; refuse truncated training")
 torch.save({"cmlm":result,"fit_count":len(result),
             "pretrained_cmlm_strict":True,"target_only_prior":True},output)
 print("CMLM_CACHE_COMPLETE",len(result),"SECONDS",round(time.monotonic()-t,1),flush=True)
 return result

class CrossGraph(nn.Module):
 def __init__(self,attention):
  super().__init__()
  self.attention=attention
  self.q=nn.Linear(128,64)
  self.k=nn.Linear(128,64)
  self.v=nn.Linear(128,64)
  self.edge=nn.Linear(4,64)
  self.score=nn.Linear(64,1,bias=False)
  self.out=nn.Linear(64,128)
  self.norm=nn.LayerNorm(128)
 def forward(self,target,binder,edges,coords_t,coords_b):
  ti=edges[0].long();bi=edges[1].long()
  if self.attention=="no_graph":return torch.zeros_like(binder)
  if ti.numel()==0:return torch.zeros_like(binder)
  # Four strictly structural edge inputs, no native AA targets
  # V68: invariant edge orientation in the binder N/CA/C local frame.
  # Same physical complex under global SO(3) must have identical scores.
  v=coords_t[ti,1,:]-coords_b[bi,1,:]
  dst=v.norm(dim=-1).clamp_min(1.e-5)
  backbone_x=coords_b[bi,2,:]-coords_b[bi,1,:]  # CA -> C
  ex=F.normalize(backbone_x,dim=-1,eps=1.e-6)
  backbone_y=coords_b[bi,0,:]-coords_b[bi,1,:]  # CA -> N
  ortho_y=backbone_y-(backbone_y*ex).sum(-1,keepdim=True)*ex
  ey=F.normalize(ortho_y,dim=-1,eps=1.e-6)
  ez=torch.cross(ex,ey,dim=-1)
  local_direction=torch.stack((
      (v*ex).sum(-1),(v*ey).sum(-1),(v*ez).sum(-1)),dim=-1)/dst[:,None]
  efeat=torch.cat((local_direction,(dst/12.0)[:,None]),dim=-1)
  q=self.q(binder[bi]);k=self.k(target[ti]);vv=self.v(target[ti])
  if self.attention=="gatv2":
   s=self.score(F.leaky_relu(q+k+self.edge(efeat),0.2)).squeeze(-1)
   max_per=torch.full((len(binder),),-1e9,device=s.device)
   max_per.scatter_reduce_(0,bi,s,reduce="amax",include_self=True)
   w=(s-max_per[bi]).exp()
  else:
   # Mean aggregation: trainable value path but no learned attention
   w=torch.ones((len(ti),),dtype=vv.dtype,device=vv.device)
  den=torch.zeros((len(binder),),device=vv.device).scatter_add_(0,bi,w).clamp_min(1.e-9)
  msg=torch.zeros((len(binder),vv.shape[-1]),device=vv.device)
  msg.index_add_(0,bi,w[:,None]*vv)
  msg=msg/den[:,None]
  # V66: exclude learned projection bias from residues with zero antigen edges.
  has_neighbor=torch.bincount(bi,minlength=len(binder))>0
  graph_output=self.norm(self.out(msg))
  return torch.where(has_neighbor[:,None],graph_output,torch.zeros_like(graph_output))

class GraphESM(nn.Module):
 def __init__(self,backbone,alphabet,attention):
  super().__init__()
  self.backbone=backbone.requires_grad_(False).eval()
  self.alphabet=alphabet
  self.attention=attention
  self.graph=CrossGraph(attention)
  self.struct_fc=nn.Linear(128,320)
  self.graph_fc=nn.Linear(128,320,bias=False)
  self.head=nn.Sequential(nn.LayerNorm(320+128),nn.Linear(448,128),
            nn.GELU(),nn.Linear(128,20))
  # near-zero residual initialization preserves CMLM original before training
  nn.init.zeros_(self.head[-1].weight);nn.init.zeros_(self.head[-1].bias)
  self.mix=nn.Parameter(torch.tensor(-2.0))
  self.injection=nn.Parameter(torch.tensor(-2.0))
 def train(self,mode=True):
  super().train(mode)
  self.backbone.eval()
  return self
 def forward(self,row,feat,device):
  target=feat["target_h"].to(device=device,dtype=torch.float32)
  binder=feat["binder_h"].to(device=device,dtype=torch.float32)
  prior=feat["prior"].to(device)
  c_t=row["target_coords"].to(device)
  c_b=row["binder_coords"].to(device)
  edges=row["edge_index"].to(device)
  context=self.graph(target,binder,edges,c_t,c_b)
  guess=prior.argmax(-1)
  seq="".join(AA[j] for j in guess.tolist())
  toks=torch.tensor([[self.alphabet.cls_idx]+
        [self.alphabet.get_idx(a) for a in seq]+[self.alphabet.eos_idx]],
        device=device,dtype=torch.long)
  delta=self.struct_fc(binder)+self.graph_fc(context)
  delta=delta*torch.sigmoid(self.injection)
  def alter(module,args,output):
   if isinstance(output,tuple):
    x=output[0]
    # upstream ESM TransformerLayer outputs [T,B,D]
    edit=torch.cat((torch.zeros_like(x[:1]),delta[:,None,:],
                   torch.zeros_like(x[-1:])),dim=0)
    return (x+edit,)+output[1:]
   x=output
   edit=torch.cat((torch.zeros_like(x[:1]),delta[:,None,:],
                   torch.zeros_like(x[-1:])),dim=0)
   return x+edit
  hook=self.backbone.layers[0].register_forward_hook(alter)
  try:
   res=self.backbone(toks,repr_layers=[6])
  finally:hook.remove()
  h=res["representations"][6][0,1:-1]
  correction=self.head(torch.cat((h,binder),dim=-1))
  # Frozen ESM's real layer 2-6 output influences the residual correction.
  return prior+torch.sigmoid(self.mix)*correction

def loss_for(logits,row,device):
 native=torch.tensor([AA.index(a) for a in row["binder_seq"]],
         device=device,dtype=torch.long)
 mask=row["contact_mask"].to(device)
 losses=F.cross_entropy(logits,native,reduction="none")
 weights=torch.where(mask,3.0,1.0)
 nll=(weights*losses).sum()/weights.sum()
 return nll,native,mask


# Pre-registered replication protocol: docs/V65_MATCHED_SEED_REPLICATION_PROTOCOL_20261027.md

# V70 frozen nested family holdout / signed anti-graph interpolation.
# No model uses existing full-FIT trained adapters; both arms start anew.
SEEDS=(11,23)
FOLDS={
 "A":("2",),
 "B":("519","313","4","2268","1633","823","779","1572","38","1510","758",
      "58","1651","798","495","747","1061","2014","1072","1978","997","1952")
}
ARMS=("no_graph","gatv2")
RECIPES=("no_graph","gatv2","mix_positive_half","mix_negative_half",
         "uncertain_positive_half","uncertain_negative_half")
def avg(seq):return sum(seq)/len(seq)
def metric(logits,row):
 native=torch.tensor([AA.index(x) for x in row["binder_seq"]],
    device=logits.device,dtype=torch.long)
 if not bool(row["contact_mask"].any()):raise RuntimeError("No native contacts")
 contact=row["contact_mask"].to(logits.device).bool()
 hit=(logits.argmax(-1)==native)
 return {"interface":float(hit[contact].float().mean()),
         "full":float(hit.float().mean()),
         "contact_nll":float(F.nll_loss(logits[contact].log_softmax(-1),native[contact]))}
def hash_file(path):
 h=hashlib.sha256()
 with open(path,"rb") as f:
  for b in iter(lambda:f.read(1048576),b""):h.update(b)
 return h.hexdigest()
def run_v70(args):
 device=torch.device("cuda" if torch.cuda.is_available() else "cpu")
 if device.type!="cuda":raise RuntimeError("V70 requires GPU")
 torch.set_num_threads(2)
 root=pathlib.Path(args.assets)
 out=pathlib.Path("/kaggle/working")
 out.mkdir(exist_ok=True,parents=True)
 t0=time.monotonic()
 deadline=t0+min(args.max_seconds,3350)
 allrows=torch.load(root/"fit_fouratom.pt",map_location="cpu",weights_only=False)["examples"]
 assert len(allrows)==935 and len({r["id"] for r in allrows})==935
 family_sets={f:set(ids) for f,ids in FOLDS.items()}
 assert not family_sets["A"].intersection(family_sets["B"])
 assert sum(r["family"] in family_sets["A"] for r in allrows)==189
 assert sum(r["family"] in family_sets["B"] for r in allrows)==178
 es,alphabet,enc,dec=load_pretrained(root,device)
 cached=cache_cmlm(allrows,enc,dec,device,out/"v70_fit_derived_cmlm_cache.pt",deadline)
 feat={z["id"]:z for z in cached}
 del enc,dec
 torch.cuda.empty_cache()
 record={
   "status":"V70_FAMILY_HOLDOUT_FIT_ONLY",
   "parent_fit_count":935,
   "all_from_original_FIT":True,
   "publisher_test_accessed":False,
   "original_external_validation_accessed":False,
   "fit_data_sha256":hash_file(root/"fit_fouratom.pt"),
   "frozen_family_groups":{a:list(b) for a,b in FOLDS.items()},
   "seed_list":list(SEEDS),"arms":list(ARMS),
   "recipes":list(RECIPES),"predeclared_uncertain_threshold":0.7,
   "epoch_target":4,"lr":0.0004,"weight_decay":0.01,
   "run_records":[],"fold_score_records":[]
 }
 # Outer fold is NOT a training set. Inference-only labels are used after every
 # model for a fold+seed has completed, without any optimizer or gradients.
 for fold,fam in FOLDS.items():
  selected=set(fam)
  trainrows=[r for r in allrows if r["family"] not in selected]
  evalrows=[r for r in allrows if r["family"] in selected]
  assert len(trainrows)+len(evalrows)==935
  assert len({r["family"] for r in trainrows}.intersection({r["family"] for r in evalrows}))==0
  assert len(evalrows)==(189 if fold=="A" else 178)
  print("V70_FOLD",fold,"TRAIN",len(trainrows),"EVAL",len(evalrows),
    "TRAIN_FAMILIES",len({r["family"] for r in trainrows}),
    "EVAL_FAMILIES",len(selected),flush=True)
  for seed in SEEDS:
   preds={}
   for arm in ARMS:
    if time.monotonic()>deadline-160:
     print("V70_TIME_CAP",fold,seed,arm,flush=True)
     (out/"v70_family_holdout_report.json").write_text(json.dumps(record,indent=2)+"\n")
     return
    set_seed(seed)
    model=GraphESM(es,alphabet,arm).to(device)
    params=[p for p in model.parameters() if p.requires_grad]
    optimizer=torch.optim.AdamW(params,lr=4e-4,weight_decay=0.01)
    begin=time.monotonic()
    history=[];steps=0
    for epoch in range(4):
     order=torch.randperm(len(trainrows),generator=torch.Generator().manual_seed(seed+epoch)).tolist()
     losses=[]
     for i in order:
      if time.monotonic()>deadline-140:break
      row=trainrows[i]
      optimizer.zero_grad(set_to_none=True)
      logits=model(row,feat[row["id"]],device)
      loss,_,_=loss_for(logits,row,device)
      if not torch.isfinite(loss):raise FloatingPointError("Invalid FIT training loss")
      loss.backward()
      torch.nn.utils.clip_grad_norm_(params,1.0)
      optimizer.step()
      steps+=1;losses.append(float(loss.detach()))
     history.append({"epoch":epoch+1,"steps":len(losses),
       "fit_loss":avg(losses) if losses else None})
     print("V70_EPOCH",fold,seed,arm,epoch+1,len(losses),history[-1]["fit_loss"],flush=True)
     if len(losses)!=len(trainrows):break
    name=f"v70_{fold}_{arm}_seed{seed}.pt"
    payload={
     "fold":fold,"seed":seed,"arm":arm,"train_count":len(trainrows),
     "heldout_count":len(evalrows),
     "epochs_completed":sum(z["steps"]==len(trainrows) for z in history),
     "steps":steps,
     "train_family_ids":sorted({r["family"] for r in trainrows}),
     "heldout_family_ids":sorted({r["family"] for r in evalrows}),
     "train_history":history,
     "fit_only":True,"publisher_test_used":False,
     "validation_panel_used":False,
     "trainable_state":{k:v.detach().cpu() for k,v in model.state_dict().items() if not k.startswith("backbone.")}
    }
    torch.save(payload,out/name)
    record["run_records"].append({"fold":fold,"seed":seed,"arm":arm,
      "checkpoint":name,"steps":steps,
      "epochs_completed":payload["epochs_completed"],"train_count":len(trainrows),
      "eval_count":len(evalrows),"time_sec":round(time.monotonic()-begin,2),
      "last_fit_loss":history[-1]["fit_loss"]})
    with torch.inference_mode():
     preds[arm]=[model(row,feat[row["id"]],device).detach().cpu() for row in evalrows]
    del model,optimizer
    torch.cuda.empty_cache()
    (out/"v70_family_holdout_report.json").write_text(json.dumps(record,indent=2)+"\n")
   # Both arms trained on trainrows only, weights frozen; evaluate heldout.
   print("V70_EVALUATE_FAMILY_HELDOUT",fold,seed,flush=True)
   all_metrics=[]
   for row,L0,Lg in zip(evalrows,preds["no_graph"],preds["gatv2"]):
    raw=Lg-L0
    uncertainty=(L0.softmax(-1).max(-1).values<0.7)[:,None].to(raw.dtype)
    scores={
      "no_graph":L0,
      "gatv2":Lg,
      "mix_positive_half":L0+0.5*raw,
      "mix_negative_half":L0-0.5*raw,
      "uncertain_positive_half":L0+0.5*uncertainty*raw,
      "uncertain_negative_half":L0-0.5*uncertainty*raw
    }
    assert set(scores)==set(RECIPES)
    all_metrics.append({
     "id":row["id"],"family":row["family"],
     "interface_count":int(row["contact_mask"].sum()),
     "uncertain_fraction":float(uncertainty.mean()),
     "metrics":{recipe:metric(pred,row) for recipe,pred in scores.items()}
    })
   score={
    "fold":fold,"seed":seed,
    "no_overlap":True,
    "train_count":len(trainrows),"heldout_count":len(evalrows),
    "metrics":{recipe:{
      name:avg([rec["metrics"][recipe][name] for rec in all_metrics])
      for name in ("full","interface","contact_nll")}
      for recipe in RECIPES},
    "family_macro":{recipe:avg([
       avg([rec["metrics"][recipe]["interface"] for rec in all_metrics if rec["family"]==family])
       for family in sorted(set(r["family"] for r in all_metrics))])
       for recipe in RECIPES},
    "uncertain_fraction":avg([rec["uncertain_fraction"] for rec in all_metrics])
   }
   record["fold_score_records"].append(score)
   (out/f"v70_{fold}_seed{seed}_heldout_per_complex.json").write_text(json.dumps(all_metrics,indent=2)+"\n")
   (out/"v70_family_holdout_report.json").write_text(json.dumps(record,indent=2)+"\n")
   print("V70_HELDOUT_MACRO",fold,seed,json.dumps({r:round(score["metrics"][r]["interface"]*100,3) for r in RECIPES}),flush=True)
   del preds
 # One fixed success gate, assessed only after all scores are available.
 rec=record["fold_score_records"]
 assert len(rec)==4 and len(record["run_records"])==8
 comparisons={}
 for recipe in RECIPES:
  if recipe=="no_graph":continue
  deltas=[100*(row["metrics"][recipe]["interface"]-row["metrics"]["no_graph"]["interface"]) for row in rec]
  full=[100*(row["metrics"][recipe]["full"]-row["metrics"]["no_graph"]["full"]) for row in rec]
  comparisons[recipe]={
   "paired_gain_pp_fold_seed":deltas,
   "mean_interface_gain_pp":avg(deltas),
   "positive_heldout_fold_seed_count":sum(x>0 for x in deltas),
   "mean_full_change_pp":avg(full),
   "internal_positive_gate":all(x>0 for x in deltas) and avg(full)>=-1 and avg(deltas)>0,
  }
 record["contrasts"]=comparisons
 record["diagnostic_any_recipe_meets_predeclared_gate"]=any(x["internal_positive_gate"] for x in comparisons.values())
 record["status"]="V70_FAMILY_HOLDOUT_COMPLETE"
 record["elapsed_sec"]=time.monotonic()-t0
 (out/"v70_family_holdout_report.json").write_text(json.dumps(record,indent=2)+"\n")
 print("V70_FINAL_CONTRASTS",json.dumps(comparisons,indent=2),flush=True)

if __name__=="__main__":
 import argparse
 p=argparse.ArgumentParser()
 p.add_argument("--assets",required=True)
 p.add_argument("--max-seconds",type=int,default=3350)
 run_v70(p.parse_args())
