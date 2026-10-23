"""V61B: learn to selectively refine full-length pretrained CMLM binder proposals.

Exact original ByProt ProteinMPNN-CMLM pretrained decoder provides whole
sequence and logits with every binder residue unknown. ESM-2 8M then reads
CMLM-proposed context and receives trained CMLM-structure GATv2 attention
inside ESM's final transformer layer. A learned, strongly CMLM-anchored
probability gate decides where the correction is credible.

This is a compact scaled adaptation, not official 650M LM-Design.
"""
from __future__ import annotations
import torch
from torch import nn
from torch.nn import functional as F
from .v59_lmdesign_adapter import LMDesignScaledAdapter, LMDesignScaledESM
from .graph import InterfaceGraph


CANONICAL="ACDEFGHIKLMNPQRSTVWY"  # 20 canonical residues
CMLM_ORDER="ARNDCQEGHILKMFPSTWYV"


def validate_orders():
    if len(set(CANONICAL))!=20 or set(CANONICAL)!=set(CMLM_ORDER):
        raise AssertionError("CMLM and ESM canonical alphabets differ")
validate_orders()


def esm_input(proposal: str, alphabet, hidden_positions=None):
    if any(a not in CANONICAL for a in proposal):
        raise ValueError("Initial CMLM binder proposal must be canonical")
    ids=torch.tensor([alphabet.get_idx(a) for a in proposal],dtype=torch.long)
    out=torch.cat((ids.new_tensor([alphabet.cls_idx]),ids,
                   ids.new_tensor([alphabet.eos_idx])))[None]
    if hidden_positions is not None:
        out[0,hidden_positions+1]=alphabet.mask_idx
    return out


class CMLMReferenceFusion(nn.Module):
    def __init__(self, backbone, *, attention="gatv2", mode="cmlm_gatv2"):
        super().__init__()
        if mode not in ("cmlm_only","cmlm_gatv2","cmlm_mean"):
            raise ValueError("Unknown arm")
        self.mode=mode
        self.alpha_order=CANONICAL
        self.structure=LMDesignScaledAdapter(
            dim=backbone.embed_dim,struct_dim=128,
            use_graph=mode!="cmlm_only",
            attention="mean" if mode=="cmlm_mean" else "gatv2",
            graph_position="structure",max_relative_change=.15)
        self.language=LMDesignScaledESM(backbone,self.structure)
        # Initially trust official CMLM; gradually learn corrections if evidence supports.
        self.confidence_gate=nn.Sequential(
            nn.Linear(7,24),nn.GELU(),nn.Linear(24,1))
        nn.init.zeros_(self.confidence_gate[-1].weight)
        with torch.no_grad():
            self.confidence_gate[-1].bias.fill_(-4.0)
        self.temperature=nn.Parameter(torch.tensor(0.0))
        self._alphabet=None

    def attach_alphabet(self,alphabet):
        self._alphabet=alphabet
        return self

    def train(self,mode=True):
        super().train(mode)
        self.language.backbone.eval()
        return self

    def forward(self,tokens,row,structure,cmlm_20):
        if self._alphabet is None:
            raise RuntimeError("Call attach_alphabet first")
        n=row["labels"].numel()
        if cmlm_20.shape!=(n,20) or tokens.shape!=(1,n+2):
            raise ValueError("Masked sequence / CMLM prediction shape disagreement")
        graph=InterfaceGraph(row["edge_index"],row["edge_features"],
                             row["n_target"],row["n_binder"])
        graph.validate()
        logits=self.language(tokens,row["target_h"],
                    structure["binder_structure"],graph,
                    structure["target_structure"])[0,1:-1]
        idx=[self._alphabet.get_idx(a) for a in CANONICAL]
        # map official ByProt order ARNDC... to output canonical index order
        indices=[CMLM_ORDER.index(a) for a in CANONICAL]
        prior=F.softmax(cmlm_20[:,indices],-1)
        esm_probs=F.softmax(logits[:,idx],-1)
        cp=prior.amax(-1)
        ep=esm_probs.amax(-1)
        ce=-(prior*prior.clamp_min(1e-9).log()).sum(-1)/2.99573227355
        ee=-(esm_probs*esm_probs.clamp_min(1e-9).log()).sum(-1)/2.99573227355
        agreement=(prior*esm_probs).sum(-1)
        contacts=torch.bincount(graph.edge_index[1],minlength=n).to(prior.dtype)
        contact_degree=(contacts.log1p()/5).clamp(max=1)
        pmasked=(tokens[0,1:-1]==self._alphabet.mask_idx).to(prior.dtype)
        features=torch.stack((cp,ep,ce,ee,agreement,contact_degree,pmasked),-1)
        gate=torch.sigmoid(self.confidence_gate(features)).squeeze(-1)
        # Exactly convex probability mixture; reference CMLM intact when gate=0.
        # Tunable temperature stays near one by bounded exponential.
        esm_adjusted=F.softmax(logits[:,idx]/torch.exp(
            self.temperature.clamp(-0.35,0.35)),-1)
        probs=(1-gate[:,None])*prior+gate[:,None]*esm_adjusted
        return {"probs":probs,"gate":gate,"esm_probs":esm_probs,
                "cmlm_probs":prior,"raw_esm_logits":logits[:,idx],
                "features":features}


def native_loss(output,labels,alphabet,*,anchor=0.03,guard=0.8):
    native=torch.tensor([CANONICAL.index(alphabet.get_tok(int(x))) for x in labels],
                        dtype=torch.long)
    final=output["probs"]
    prior=output["cmlm_probs"]
    logp=final.clamp_min(1e-10).log()
    nll=F.nll_loss(logp,native)
    with torch.no_grad():
        base=F.nll_loss(prior.clamp_min(1e-10).log(),native,reduction="none")
    observed=F.nll_loss(logp,native,reduction="none")
    worsening=F.relu(observed-base).square().mean()
    gate=output["gate"].square().mean()
    return nll+guard*worsening+anchor*gate,{
        "nll":float(nll.detach()),
        "anchor_gate_sq":float(gate.detach()),
        "excess_worsening":float(worsening.detach())
    }


def init_tokens(proposal,alphabet):
    return esm_input(proposal,alphabet)


def refine_sequence(fusion,alphabet,row,structure,cmlm,*,iterations=5):
    """Repeatedly update ALL complete-binder positions from CMLM initialization.

    Confidence-based skeptical mask-predict shrinks the remasked subset after
    each forward; proposal never receives native binder sequence labels.
    Unlike official LM-Design, this is a structurally adapted 8M/convex-fusion
    implementation, which can return an unchanged CMLM sequence.
    """
    if not 1<=iterations<=20:
        raise ValueError("Iterations must be in 1..20")
    proposal=cmlm["sequence"]
    n=len(proposal)
    tokens=init_tokens(proposal,alphabet)
    first=None
    rows=[]
    for step in range(iterations):
        with torch.no_grad():
            out=fusion(tokens,row,structure,cmlm["logits_20"])
            maximum,indices=out["probs"].max(-1)
            aa=CANONICAL
            proposed="".join(aa[int(x)] for x in indices)
            next_tokens=init_tokens(proposed,alphabet)
            if first is None:first=proposed
            remask=0
            if step+1<iterations:
                remask=max(1,int(n*(1-(step+1)/iterations)))
                uncertain=maximum.argsort()[:remask]
                next_tokens[0,uncertain+1]=alphabet.mask_idx
            rows.append({
                "iteration":step+1,"positions_scored":n,
                "unmasked_after_iteration":n-remask,
                "remasked_for_next_iteration":remask,
                "mean_fusion_weight":float(out["gate"].mean()),
                "mean_confidence":float(maximum.mean()),
                "changed_vs_original_cmlm":sum(a!=b for a,b in zip(proposed,proposal)),
            })
            tokens=next_tokens
    seq="".join(alphabet.get_tok(int(x)) for x in tokens[0,1:-1])
    if len(seq)!=n or any(x not in CANONICAL for x in seq):
        raise AssertionError("Full binder output corrupted")
    return {"sequence":seq,"first_pass":first,"iterations":rows}
