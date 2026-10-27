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
SEEDS = (11, 23, 37, 51)
ARMS = ("gatv2",)
def run_replicates(args):
    device=torch.device("cuda" if torch.cuda.is_available() else "cpu")
    if device.type!="cuda":
        raise RuntimeError("NO_GPU_AVAILABLE: fail-closed, don't run CPU fallback")
    torch.set_num_threads(2)
    output=pathlib.Path("/kaggle/working")
    output.mkdir(exist_ok=True,parents=True)
    start=time.monotonic()
    deadline=start+min(args.max_seconds,3450)
    print("V68_START_FIT_ONLY_LOCAL_FRAME",torch.cuda.get_device_name(0),
          "seeds",SEEDS,"arms",ARMS,flush=True)
    root=pathlib.Path(args.assets)
    fit=torch.load(root/"fit_fouratom.pt",map_location="cpu",weights_only=False)["examples"]
    if len(fit)!=935:raise ValueError("Frozen FIT structure count mismatch")
    if len({r["id"] for r in fit})!=935:raise ValueError("Duplicate FIT structure ID")
    # All pretrained weights are frozen; this cache is generated from FIT only.
    esm,alphabet,encoder,decoder=load_pretrained(root,device)
    features=cache_cmlm(fit,encoder,decoder,device,output/"v68_fit_only_pretrained_cmlm_features.pt",deadline)
    del encoder,decoder
    torch.cuda.empty_cache()
    features={f["id"]:f for f in features}
    summary={
       "status":"V68_LOCAL_FRAME_GAT_FIT_ONLY",
       "data":"SAbDab2 v0.3.0 935 FIT; validation absent; test absent",
       "no_validation_access":True,"no_test_access":True,
       "v65_original_seeds_preserved_not_retrained":True,
       "seed_schedule":[11,23,37,51],"arms":["gatv2"],
       "epochs_target":4,"optimizer":"AdamW","lr":0.0004,"weight_decay":0.01,
       "contact_loss_weight":3.0,
       "same_graph_parameterization_for_all_arms":True,
       "zero_no_neighbor_graph_output":True,
       "v68_single_implementation_change":"GATv2 edge directions expressed in binder-local N-CA-C orthonormal frame; V66 zero-neighbor masking preserved",
       "note_no_graph":"graph message zero; head, structure residual and frozen ESM+pretrained CMLM unchanged",
       "runs":[]
    }
    for seed in SEEDS:
       for arm in ARMS:
           if seed==7 and arm!="no_graph":
               continue
           if time.monotonic()>deadline-120:
               print("REPLICATION_BUDGET_STOP",seed,arm,flush=True)
               (output/"v68_local_frame_training_report.json").write_text(json.dumps(summary,indent=2)+"\n")
               return
           set_seed(seed)
           net=GraphESM(esm,alphabet,arm).to(device)
           trainable=[p for p in net.parameters() if p.requires_grad]
           opt=torch.optim.AdamW(trainable,lr=4e-4,weight_decay=0.01)
           runstart=time.monotonic()
           total_steps=0;epoch_summaries=[];finished=0
           for epoch in range(4):
               order=torch.randperm(935,generator=torch.Generator().manual_seed(seed+epoch)).tolist()
               losses=[]
               for ind in order:
                   if time.monotonic()>deadline-90: break
                   row=fit[ind]
                   opt.zero_grad(set_to_none=True)
                   logits=net(row,features[row["id"]],device)
                   loss,_,_=loss_for(logits,row,device)
                   if not torch.isfinite(loss): raise FloatingPointError("Nonfinite fit loss")
                   loss.backward()
                   torch.nn.utils.clip_grad_norm_(trainable,1.0)
                   opt.step()
                   losses.append(float(loss.detach()))
                   total_steps+=1
               if len(losses)==935:finished+=1
               epoch_summaries.append({"epoch":epoch+1,"steps":len(losses),
                    "fit_loss":sum(losses)/len(losses) if losses else None})
               print("EPOCH",seed,arm,epoch+1,"steps",len(losses),
                     "loss",epoch_summaries[-1]["fit_loss"],flush=True)
               if len(losses)!=935:break
           ckpt={
             "trainable":{k:v.detach().cpu() for k,v in net.state_dict().items()
                         if not k.startswith("backbone.")},
             "arm":arm,"seed":seed,"steps":total_steps,
             "complete_epochs":finished,"history":epoch_summaries,
             "trainable_params":sum(p.numel() for p in trainable),
             "native_contact_threshold_ca_A":10,"edge_cutoff_ca_A":12,
             "validation_used":False,"test_used":False,
             "pretrained_models_frozen":True,
             "zero_no_neighbor_graph_output":True,
             "edge_frame":"binder_N_CA_C_SO3_invariant",
             "elapsed_s":time.monotonic()-runstart,
           }
           name=f"v68_local_frame_{arm}_seed{seed}.pt"
           torch.save(ckpt,output/name)
           s={"seed":seed,"arm":arm,"checkpoint":name,"steps":total_steps,
             "epochs_finished":finished,"elapsed_s":round(time.monotonic()-runstart,2),
             "last_fit_loss":epoch_summaries[-1]["fit_loss"],"trainable_params":ckpt["trainable_params"]}
           summary["runs"].append(s)
           (output/"v68_local_frame_training_report.json").write_text(json.dumps(summary,indent=2)+"\n")
           print("REPLICATION_CHECKPOINT_SAVED",json.dumps(s),flush=True)
           del opt,net
           torch.cuda.empty_cache()
    summary["elapsed_s"]=time.monotonic()-start
    summary["status"]="V68_LOCAL_FRAME_FIT_TRAINING_COMPLETED"
    (output/"v68_local_frame_training_report.json").write_text(json.dumps(summary,indent=2)+"\n")
    print("V68_ALL_TRAINING_COMPLETED",len(summary["runs"]),flush=True)

if __name__=="__main__":
    import argparse
    pa=argparse.ArgumentParser()
    pa.add_argument("--assets",required=True)
    pa.add_argument("--max-seconds",type=int,default=3350)
    run_replicates(pa.parse_args())
