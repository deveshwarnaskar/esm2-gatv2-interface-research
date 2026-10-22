"""V49 policy evidence inside contact messages and a measured-response readout.

Experimental known-reference mutation-response model; frozen V49 is unchanged.
Reliability is a source-cross-fitted heuristic, NOT a calibrated probability.
"""
from dataclasses import dataclass
import numpy as np
import torch
from torch import nn
from .evidence_conditioned_adapter import EvidenceResponsePanel,EvidenceConditionedGATv2
from .v49_internal_adapter import panel_from_v49_predictions

@dataclass(frozen=True)
class PolicyEvidencePanel(EvidenceResponsePanel):
    context: torch.Tensor  # eligible regime, selected SACT, normalized calibration error
    def validate(self,n):
        super().validate(n)
        if self.context.shape!=(3,) or not torch.isfinite(self.context).all():
            raise ValueError("policy context must contain three finite features")
        if self.context.device!=self.scores.device:
            raise ValueError("context device mismatch")

class PolicyConditionedGATv2(EvidenceConditionedGATv2):
    def __init__(self,dim,hidden_dim=64):
        super().__init__(dim,edge_dim=16,hidden_dim=hidden_dim)
        self.policy_embed=nn.Linear(3,hidden_dim,bias=False)
    def _embed(self,response):
        memory,present=super()._embed(response)
        if isinstance(response,PolicyEvidencePanel):
            memory=(memory+self.policy_embed(response.context)[None,:])*present
        return memory,present

def crossfit_feature_reliability(predicted,observed,visible,reference_scale):
    """Inputs must be source-only OUT-OF-FOLD predictions; exclude their anchors."""
    p=np.asarray(predicted,float);y=np.asarray(observed,float);mask=np.asarray(visible,bool)
    if p.ndim!=2 or p.shape!=y.shape or p.shape!=mask.shape:
        raise ValueError("source prediction/truth/mask shapes disagree")
    if not np.isfinite(p).all() or not np.isfinite(y).all() or reference_scale<=0:
        raise ValueError("invalid source values or scale")
    counts=mask.sum(0)
    mse=((p-y)**2*mask).sum(0)/np.maximum(counts,1)
    reliability=1/(1+np.sqrt(mse)/reference_scale)
    return np.where(counts>0,reliability,0.)

def policy_panel(reference,mutation_ids,prediction,feature_reliability,policy,calibration,source_scale):
    """Accept only the allowed target calibration values, NEVER a full target vector."""
    pred=np.asarray(prediction,float)
    rel=np.asarray(feature_reliability,float)
    cal=np.asarray(calibration,float)
    anchors=np.asarray(policy.anchors,int)
    if pred.shape!=rel.shape or cal.shape!=(len(anchors),) or source_scale<=0:
        raise ValueError("prediction/reliability/calibration contract mismatch")
    if not np.isfinite(rel).all() or np.any(rel<0) or np.any(rel>1):
        raise ValueError("reliability must be finite in [0,1]")
    err=float(np.sqrt(np.mean((pred[anchors]-cal)**2))/source_scale)
    calibration_factor=1/(1+err)
    panel=panel_from_v49_predictions(reference,mutation_ids,pred)
    sums=np.zeros(len(reference));counts=np.zeros(len(reference))
    for (position,_,_),r in zip(mutation_ids,rel):
        sums[position]+=r;counts[position]+=1
    residue_rel=np.divide(sums,counts,out=np.zeros_like(sums),where=counts>0)*calibration_factor
    context=torch.tensor([float(policy.gate["eligible"]),
                          float(policy.chosen["family"]=="SACT"),err],dtype=torch.float32)
    out=PolicyEvidencePanel(panel.scores,panel.available,torch.tensor(residue_rel,dtype=torch.float32),context)
    out.validate(len(reference))
    return out

class ContactResponseModel(nn.Module):
    """Trainable response residual from genuine internal ESM-2 contact intervention.

    Full arm has NO direct evidence-to-readout shortcut. With zero reliability
    or no contacts it returns exactly the frozen V49 prediction.
    Late fusion is an explicit equally informed experimental control.
    """
    def __init__(self,backbone,arm):
        super().__init__()
        if arm not in ("internal","graph_only","late_fusion"):
            raise ValueError("invalid arm")
        self.backbone=backbone.requires_grad_(False).eval()
        self.adapter=PolicyConditionedGATv2(backbone.embed_dim)
        self.arm=arm
        d=backbone.embed_dim
        self.hidden_project=nn.Linear(d,32,bias=False)
        self.mutation_project=nn.Linear(d,32,bias=False)
        self.readout=nn.Sequential(nn.Linear(64,32,bias=False),nn.SiLU(),nn.Linear(32,1,bias=False))
        self.late_projection=nn.Linear(64,d,bias=False)
        self.late_gate=nn.Parameter(torch.zeros(()))
    def train(self,mode=True):
        super().train(mode);self.backbone.eval();return self
    def forward(self,binder_tokens,target_states,graph,panel,positions,mutant_tokens,
                wt_tokens,base_hidden,v49_prediction):
        panel.validate(graph.n_binder)
        response=panel if self.arm=="internal" else None
        def hook(module,inputs,output):
            states,attention=output
            update=self.adapter(states[1:-1,0],target_states,graph,response)
            return torch.cat((states[:1],update[:,None,:],states[-1:]),0),attention
        handle=self.backbone.layers[2].register_forward_hook(hook)
        try:
            hidden=self.backbone(binder_tokens,repr_layers=[6])["representations"][6][0,1:-1]
        finally:handle.remove()
        delta=hidden-base_hidden
        if self.arm=="late_fusion":
            memory,_=self.adapter._embed(panel)
            delta=delta+torch.tanh(self.late_gate)*self.late_projection(memory)
        mutation_embedding=(self.backbone.embed_tokens(mutant_tokens)-
                            self.backbone.embed_tokens(wt_tokens)).detach()
        h=self.hidden_project(delta[positions])
        a=self.mutation_project(mutation_embedding)
        correction=self.readout(torch.cat((h,h*a),-1)).squeeze(-1)
        contact=torch.zeros(graph.n_binder,dtype=torch.bool,device=hidden.device)
        contact[graph.edge_index[1]]=True
        # Equal eligibility mask across full and control arms.
        valid=contact[positions].to(correction.dtype)*panel.reliability[positions]
        return v49_prediction+valid*correction

def calibrate_response_residual(v49_scores,neural_scores,anchors,target_calibration,source_scale):
    """Fixed low-shot residual calibration using ONLY permitted target anchors.

    Shrink a source-trained neural residual toward zero, allow no sign reversal,
    and compare against a V49 intercept-only control on the exact same anchors.
    No full target outcome vector is accepted. Strength = the fixed anchor count.
    This is an inference safeguard, not a new architecture or probability model.
    """
    base=np.asarray(v49_scores,float);neural=np.asarray(neural_scores,float)
    a=np.asarray(anchors,int);cal=np.asarray(target_calibration,float)
    if base.ndim!=1 or neural.shape!=base.shape or cal.shape!=(len(a),) or len(a)<2:
        raise ValueError("calibration shapes disagree")
    if len(set(a.tolist()))!=len(a) or np.any(a<0) or np.any(a>=len(base)):
        raise ValueError("invalid calibration indices")
    if source_scale<=0 or not all(np.isfinite(x).all() for x in (base,neural,cal)):
        raise ValueError("invalid calibration values or source scale")
    correction=neural-base
    residual=cal-base[a]
    x=correction[a]-correction[a].mean()
    y=residual-residual.mean()
    alpha=float(np.clip(np.dot(x,y)/(np.dot(x,x)+len(a)*source_scale**2),0.,1.))
    intercept=float(residual.mean()-alpha*correction[a].mean())
    return base+intercept+alpha*correction,base+float(residual.mean()),dict(
        alpha=alpha,intercept=intercept,anchor_count=len(a),
        strength=len(a),scope="allowed calibration only; no outer evaluation values")
