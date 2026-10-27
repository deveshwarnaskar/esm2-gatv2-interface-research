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
  if ti.numel()==0:return torch.zeros_like(binder)
  # Four strictly structural edge inputs, no native AA targets
  v=coords_t[ti,1,:]-coords_b[bi,1,:]
  dst=v.norm(dim=-1).clamp_min(1.e-5)
  efeat=torch.cat((v/dst[:,None],(dst/12.0)[:,None]),dim=-1)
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
  return self.norm(self.out(msg))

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

def save_arm(model,optimizer,arm,history,step,out_dir,start,elapsed_cap,fully_done):
 path=out_dir/f"v65_{arm}_seed7.pt"
 state={k:v.detach().cpu() for k,v in model.state_dict().items()
        if not k.startswith("backbone.")}
 torch.save({"trainable":state,"optimizer":optimizer.state_dict(),
             "arm":arm,"seed":7,"steps":step,"history":history,
             "pretrained_models_frozen":True,"sealed_test_used":False,
             "validation_used":False,"complete_epochs":fully_done,
             "elapsed_gpu_sec":round(time.monotonic()-start,2)},path)
 print("SAVED",str(path),"STEP",step,flush=True)

def run(args):
 device=torch.device("cuda" if torch.cuda.is_available() else "cpu")
 if device.type!="cuda":raise RuntimeError("GPU quota unavailable; do not train on Kaggle CPU")
 torch.set_num_threads(2)
 set_seed(7)
 root=pathlib.Path(args.assets)
 out=pathlib.Path("/kaggle/working");out.mkdir(exist_ok=True,parents=True)
 start=time.monotonic()
 # Exactly one approved fit_only zip will be unpacked before this starts.
 examples=torch.load(root/"fit_fouratom.pt",map_location="cpu",
                     weights_only=False)["examples"]
 if len(examples)!=935:raise RuntimeError("Expected exactly 935 FIT structures")
 print("GPU",torch.cuda.get_device_name(0),"FIT",len(examples),flush=True)
 backbone,alphabet,encoder,decoder=load_pretrained(root,device)
 stop_at=start+min(args.max_seconds,3600)
 feat_path=out/"v65_cmlm_features_fit.pt"
 if feat_path.exists():
  cached=torch.load(feat_path,map_location="cpu",weights_only=False)["cmlm"]
 else:
  cached=cache_cmlm(examples,encoder,decoder,device,feat_path,stop_at)
 assert [x["id"] for x in examples]==[r["id"] for r in cached]
 del encoder,decoder
 torch.cuda.empty_cache()
 feature_cache={a["id"]:a for a in cached}
 parameters_logged={}
 # Equal opportunity: cap EACH arm to a similar time / steps.
 budget_remaining=stop_at-time.monotonic()
 if budget_remaining<240:raise RuntimeError("Insufficient GPU time left for matched model comparison")
 arm_budget=(budget_remaining-120)/2
 summary={"task":"native sequence recovery on VHH protein-antigen structures",
     "fit_count":935,"test_accessed":False,"validation_accessed":False,
     "esm2_pretrained":True,"cmlm_encoder_decoder_pretrained":True,
     "arms":{},"time_budget_seconds":args.max_seconds}
 for arm in ("mean","gatv2"):
  if time.monotonic()>stop_at-120:break
  set_seed(7)
  net=GraphESM(backbone,alphabet,arm).to(device)
  params=[p for p in net.parameters() if p.requires_grad]
  optimizer=torch.optim.AdamW(params,lr=4e-4,weight_decay=0.01)
  model_start=time.monotonic()
  deadline=min(model_start+arm_budget,stop_at-60)
  step=0;history=[];epochs_finished=0
  for epoch in range(4):
   order=torch.randperm(len(examples),generator=torch.Generator().manual_seed(7+epoch)).tolist()
   losses=[]
   for pos in order:
    if time.monotonic()>=deadline:break
    row=examples[pos]
    optimizer.zero_grad(set_to_none=True)
    logits=net(row,feature_cache[row["id"]],device)
    loss,truth,iface=loss_for(logits,row,device)
    if not torch.isfinite(loss):raise FloatingPointError("Nonfinite loss")
    loss.backward()
    torch.nn.utils.clip_grad_norm_(params,1.0)
    optimizer.step()
    losses.append(float(loss.detach()))
    step+=1
    if step%150==0:
     print(json.dumps({"arm":arm,"steps":step,
       "avg_recent_loss":round(sum(losses[-40:])/len(losses[-40:]),4),
       "elapsed_s":round(time.monotonic()-start,1)}),flush=True)
   if len(losses)==len(order):epochs_finished+=1
   history.append({"epoch":epoch+1,"steps_in_epoch":len(losses),
       "loss_mean":sum(losses)/len(losses) if losses else None})
   if time.monotonic()>=deadline:break
  save_arm(net,optimizer,arm,history,step,out,start,args.max_seconds,epochs_finished)
  summary["arms"][arm]={"steps":step,"completed_epochs":epochs_finished,
   "history":history,"elapsed_s":round(time.monotonic()-model_start,2)}
  del optimizer,net
  torch.cuda.empty_cache()
 (out/"v65_training_report.json").write_text(json.dumps(summary,indent=2)+"\n")
 print("PILOT_DONE",json.dumps(summary),flush=True)

if __name__=="__main__":
 import argparse
 p=argparse.ArgumentParser()
 p.add_argument("--assets",required=True)
 p.add_argument("--max-seconds",type=int,default=3500)
 run(p.parse_args())

