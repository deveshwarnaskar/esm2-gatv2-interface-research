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

# V69 train-only preregistered signed graph correction with frozen base.
# See docs/V69_FROZEN_PROTOCOL_20261028.md.
SEEDS = (11,23,37,51)
ARMS = ("aligned","shuffled")
class SignedGatedResidual(nn.Module):
 def __init__(self):
  super().__init__()
  self.graph=CrossGraph("gatv2")
  self.delta_head=nn.Linear(128,20,bias=False)
  nn.init.zeros_(self.delta_head.weight)
  self.gate=nn.Sequential(nn.Linear(3,16),nn.Tanh(),nn.Linear(16,1))
 def forward(self,row,feat,base_logits,arm="aligned",seed=11):
  # Baseline logits are frozen, and native binder residues are NOT model inputs.
  base_logits=base_logits.detach()
  target=feat["target_h"].to(device=base_logits.device,dtype=torch.float32)
  binder=feat["binder_h"].to(device=base_logits.device,dtype=torch.float32)
  if arm=="shuffled":
   h=hashlib.sha256(f"V69_target_shuffle:{seed}:{row['id']}".encode()).hexdigest()
   gen=torch.Generator(device="cpu").manual_seed(int(h[:14],16))
   ix=torch.randperm(len(target),generator=gen).to(base_logits.device)
   if len(ix)>1 and bool((ix==torch.arange(len(ix),device=ix.device)).all()):
    ix=ix.roll(1)
   target=target[ix]
  elif arm!="aligned":raise ValueError("Unknown arm")
  context=self.graph(target,binder,row["edge_index"].to(base_logits.device),
       row["target_coords"].to(base_logits.device),row["binder_coords"].to(base_logits.device))
  p=base_logits.softmax(-1)
  uncertainty=1-p.max(-1).values
  entropy=-(p*p.clamp_min(1e-8).log()).sum(-1)/math.log(20)
  top2=p.topk(2,dim=-1).values
  margin=top2[:,0]-top2[:,1]
  degree=torch.bincount(row["edge_index"][1].long().to(base_logits.device),
     minlength=row["binder_n"]).to(base_logits.dtype)
  degree=torch.log1p(degree)/math.log(64)
  signed_gate=torch.tanh(self.gate(torch.stack((uncertainty,entropy,degree),dim=-1)))
  correction=0.5*signed_gate*torch.tanh(self.delta_head(context))
  assert correction.shape==base_logits.shape
  return base_logits+correction, correction, signed_gate

def hash_file(path):
 h=hashlib.sha256()
 with open(path,"rb") as f:
  for piece in iter(lambda:f.read(1024*1024),b""):h.update(piece)
 return h.hexdigest()

def train_v69(args):
 device=torch.device("cuda" if torch.cuda.is_available() else "cpu")
 if device.type!="cuda":raise RuntimeError("CUDA required; do not silently train on CPU")
 torch.set_num_threads(2)
 root=pathlib.Path(args.assets)
 checkpoint_root=pathlib.Path(args.checkpoints)
 out=pathlib.Path("/kaggle/working")
 out.mkdir(exist_ok=True,parents=True)
 started=time.monotonic();stop=started+min(args.max_seconds,3350)
 data=torch.load(root/"fit_fouratom.pt",weights_only=False,map_location="cpu")["examples"]
 assert len(data)==935 and len({r["id"] for r in data})==935
 esm,alphabet,encoder,decoder=load_pretrained(root,device)
 priors=cache_cmlm(data,encoder,decoder,device,
       out/"v69_fit_only_cmlm_features.pt",stop)
 del encoder,decoder
 torch.cuda.empty_cache()
 feat={f["id"]:f for f in priors}
 metadata={
  "status":"V69_SIGNED_GATE_FIT_ONLY",
  "fit_count":935,
  "validation_accessed":False,"publisher_test_accessed":False,
  "seeds":list(SEEDS),"arms":list(ARMS),
  "epochs_target":4,"lr":0.0004,"weight_decay":0.01,
  "loss_regularizer":0.20,
  "delta_bound_logit_absolute":0.50,
  "base_logits_and_pretrained_weights_frozen":True,
  "gate_sign":"signed tanh, can be positive/negative/near-zero",
  "fit_features_sha256":hash_file(root/"fit_fouratom.pt"),
  "runs":[]
 }
 for seed in SEEDS:
  if time.monotonic()>stop-180:break
  # Real pretrained base remains fixed; cache its FIT-only predictions once per seed.
  ckpath=checkpoint_root/f"v65_repl_no_graph_seed{seed}.pt"
  ck=torch.load(ckpath,weights_only=False,map_location="cpu")
  assert ck["arm"]=="no_graph" and ck["seed"]==seed and ck["steps"]==3740 and ck["complete_epochs"]==4
  frozen=GraphESM(esm,alphabet,"no_graph").to(device).eval()
  missing,extra=frozen.load_state_dict(ck["trainable"],strict=False)
  if extra or any(not s.startswith("backbone.") for s in missing):
   raise RuntimeError("Frozen no-graph state mismatch")
  frozen.requires_grad_(False)
  logits={}
  with torch.no_grad():
   for i,r in enumerate(data):
    logits[r["id"]]=frozen(r,feat[r["id"]],device).detach()
    if (i+1)%200==0:print("FROZEN_BASE_CACHED",seed,i+1,flush=True)
  del frozen
  baseline_ck_sha=hash_file(ckpath)
  for arm in ARMS:
   if time.monotonic()>stop-130:
    print("V69_TIME_CAP_INTERRUPTED",seed,arm,flush=True)
    (out/"v69_training_report.json").write_text(json.dumps(metadata,indent=2)+"\n")
    return
   set_seed(seed)
   model=SignedGatedResidual().to(device)
   opt=torch.optim.AdamW(model.parameters(),lr=4e-4,weight_decay=.01)
   # At initialization model returns exactly the frozen no-graph outputs.
   with torch.no_grad():
    test,_delta,_gate=model(data[0],feat[data[0]["id"]],logits[data[0]["id"]],arm,seed)
    assert torch.equal(test,logits[data[0]["id"]]),"BASELINE NOT EXACT AT INIT"
   steps=0;history=[];runstarted=time.monotonic()
   for epoch in range(4):
    order=torch.randperm(935,generator=torch.Generator().manual_seed(seed+epoch)).tolist()
    losses=[]
    for index in order:
     if time.monotonic()>stop-120:break
     row=data[index]
     base=logits[row["id"]]
     opt.zero_grad(set_to_none=True)
     current,correction,gate=model(row,feat[row["id"]],base,arm,seed)
     loss,_,_=loss_for(current,row,device)
     regularization=0.20*correction.square().mean()
     objective=loss+regularization
     if not torch.isfinite(objective):raise FloatingPointError("Nonfinite signed graph fit loss")
     objective.backward()
     torch.nn.utils.clip_grad_norm_(model.parameters(),1.0)
     opt.step()
     steps+=1;losses.append(float(objective.detach()))
    history.append({"epoch":epoch+1,"steps":len(losses),
       "fit_loss":sum(losses)/len(losses) if losses else None})
    print("V69_EPOCH",seed,arm,epoch+1,"steps",len(losses),"loss",history[-1]["fit_loss"],flush=True)
    if len(losses)<935:break
   report_gate=[]
   with torch.no_grad():
    for row in data[:64]:
     _,delta,g=model(row,feat[row["id"]],logits[row["id"]],arm,seed)
     report_gate.append({"gate_negative_fraction":float((g<0).float().mean()),
      "gate_abs_mean":float(g.abs().mean()),"delta_abs_mean":float(delta.abs().mean()),
      "delta_abs_max":float(delta.abs().max())})
   stats={k:sum(r[k] for r in report_gate)/len(report_gate) for k in report_gate[0]}
   stored={
     "arm":arm,"seed":seed,"steps":steps,"complete_epochs":sum(r["steps"]==935 for r in history),
     "model_state":{k:v.detach().cpu() for k,v in model.state_dict().items()},
     "baseline_ck_sha256":baseline_ck_sha,
     "pretrained_frozen":True,"fit_only":True,"validation_used":False,"test_used":False,
     "loss_regularizer":.20,"bounded_delta_abs_logit":.50,
     "history":history,"diagnostic_gate_fit":stats
   }
   name=f"v69_signed_{arm}_seed{seed}.pt"
   torch.save(stored,out/name)
   metadata["runs"].append({"seed":seed,"arm":arm,"checkpoint":name,
    "steps":steps,"complete_epochs":stored["complete_epochs"],"time_sec":round(time.monotonic()-runstarted,2),
    "last_fit_loss":history[-1]["fit_loss"],"baseline_ck_sha256":baseline_ck_sha,
    "model_params":sum(p.numel() for p in model.parameters()),"fit_gate":stats})
   (out/"v69_training_report.json").write_text(json.dumps(metadata,indent=2)+"\n")
   print("V69_SAVED",seed,arm,"epochs",stored["complete_epochs"],"gate",stats,flush=True)
   del model,opt
  del logits
  torch.cuda.empty_cache()
 metadata["elapsed_seconds"]=time.monotonic()-started
 metadata["status"]="V69_ALL_MATCHED_FIT_TRAINING_COMPLETED"
 (out/"v69_training_report.json").write_text(json.dumps(metadata,indent=2)+"\n")
 print("V69_TRAINING_COMPLETED",len(metadata["runs"]),"SECONDS",round(metadata["elapsed_seconds"],1),flush=True)

if __name__=="__main__":
 import argparse
 ap=argparse.ArgumentParser()
 ap.add_argument("--assets",required=True)
 ap.add_argument("--checkpoints",required=True)
 ap.add_argument("--max-seconds",type=int,default=3350)
 train_v69(ap.parse_args())
