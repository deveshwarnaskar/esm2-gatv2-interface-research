"""Small-scale LM-Design architecture adaptation using official pretrained CA-MPNN.

NOT the original LM-Design 650M checkpoint or a replication of its paper results.
ByProt: https://github.com/BytedProtein/ByProt (see licenses).

Same key mechanisms as LM-Design: pretrained structure representations,
cross-attention structural adapter and bottleneck FFN injected BEFORE ESM
prediction head. Ours replaces ProteinMPNN-CMLM with a separately pretrained
official CA-ProteinMPNN and uses ESM-2 8M for CPU feasibility.

Optional target-binder GATv2 branch lets us measure whether interface
attention helps *after* a pretrained structural encoder is introduced.
"""
from __future__ import annotations
import torch
from torch import nn
from torch.nn import functional as F
from .adapter import CrossInterfaceAdapter
from .graph import InterfaceGraph


class LMDesignScaledAdapter(nn.Module):
    def __init__(self, dim: int, struct_dim: int = 128, *,
                 use_graph: bool = False, attention: str = "gatv2",
                 max_relative_change: float = 0.15, graph_position: str = "query"):
        super().__init__()
        if dim <= 0 or struct_dim <= 0 or not (0 < max_relative_change <= 1):
            raise ValueError("Invalid model dimension or hidden intervention cap")
        self.max_relative_change = float(max_relative_change)
        self.use_graph = bool(use_graph)
        if graph_position not in {"query", "structure"}:
            raise ValueError("graph_position must be query or structure")
        self.graph_position = graph_position
        self.graph = (CrossInterfaceAdapter(struct_dim if graph_position=="structure" else dim, edge_dim=31, hidden_dim=64,
                                           attention=attention) if use_graph else None)
        if self.graph is not None:
            with torch.no_grad():
                self.graph.gate.fill_(0.15)
        # LM-Design's actual core: pretrained structural features serve
        # as keys and values of an adapter cross-attention block.
        heads=4 if dim % 4 == 0 else 1
        self.q_norm=nn.LayerNorm(dim)
        self.cross_attention=nn.MultiheadAttention(dim, num_heads=heads,
                                      kdim=struct_dim, vdim=struct_dim,
                                      batch_first=True, dropout=0.0)
        self.struct_to_hidden=nn.Linear(struct_dim, dim, bias=False) if use_graph and graph_position=="structure" else None
        self.ffn=nn.Sequential(nn.LayerNorm(dim),nn.Linear(dim,dim//2),
                               nn.GELU(),nn.Linear(dim//2,dim))
        self.router=nn.Sequential(nn.Linear(3,16),nn.GELU(),nn.Linear(16,1))
        with torch.no_grad():
            self.router[-1].bias.fill_(-1.0)
        self.last_stats={}

    def forward(self, binder, target, binder_structure, graph: InterfaceGraph, target_structure=None):
        graph.validate()
        if binder.ndim!=2 or binder.size(0)!=graph.n_binder:
            raise ValueError("Binder hidden states misalign with interface graph")
        if target.shape != (graph.n_target,binder.size(-1)):
            raise ValueError("Target ESM representation misalignment")
        if binder_structure.shape != (graph.n_binder, self.cross_attention.kdim):
            raise ValueError("CA-ProteinMPNN structural embedding misalignment")
        if binder_structure.requires_grad:
            raise ValueError("Structure-only pretrained features must be detached")
        if self.graph is None:
            delta_graph=binder.new_zeros(binder.shape)
            structure_context=binder_structure
        elif self.graph_position == "query":
            delta_graph=self.graph(binder,target,graph)-binder
            structure_context=binder_structure
        else:
            if target_structure is None or target_structure.shape != (graph.n_target, self.cross_attention.kdim):
                raise ValueError("Structure-key GATv2 requires aligned target ProteinMPNN features")
            graph_delta=self.graph(binder_structure,target_structure,graph)-binder_structure
            delta_graph=self.struct_to_hidden(graph_delta)
            structure_context=binder_structure+graph_delta
        q=self.q_norm(binder+delta_graph if self.graph_position=="query" else binder)
        # Own structural encoder is frozen; learned adapter cross-attends to
        # its per-position features, not target binder residue identities.
        cross,_=self.cross_attention(
            q[None],structure_context[None],structure_context[None],need_weights=False)
        cross=cross[0]
        structure_residual=cross+self.ffn(cross)
        xnorm=binder.square().mean(-1).add(1e-8).sqrt()
        contrast=delta_graph.square().mean(-1).add(1e-8).sqrt()
        crossnorm=structure_residual.square().mean(-1).add(1e-8).sqrt()
        counts=torch.bincount(graph.edge_index[1],minlength=graph.n_binder).to(binder.dtype)
        feats=torch.stack((contrast/xnorm, crossnorm/xnorm,
                           counts.log1p()/5.0),-1)
        gate=self.router(feats).sigmoid().squeeze(-1)
        combined=structure_residual + delta_graph
        weighted=combined*gate[:,None]
        limit=self.max_relative_change*xnorm
        wnorm=weighted.square().mean(-1).add(1e-12).sqrt()
        correction=weighted*(limit/wnorm).clamp(max=1)[:,None]
        self.last_stats={
            "mean_gate":float(gate.detach().mean()),
            "mean_relative_change":float((correction.detach().square().mean(-1).sqrt() /
                                           xnorm.detach()).mean())
        }
        return binder+correction


class LMDesignScaledESM(nn.Module):
    def __init__(self, backbone: nn.Module, adapter: LMDesignScaledAdapter,
                 after_layer: int | None = None):
        super().__init__()
        if after_layer is None:
            after_layer=backbone.num_layers
        if not (1<=after_layer<=backbone.num_layers):
            raise ValueError("Structural adapter layer out of bounds")
        if backbone.embed_dim!=adapter.q_norm.normalized_shape[0]:
            raise ValueError("Adapter hidden dimension must equal ESM dimension")
        self.backbone=backbone.requires_grad_(False).eval()
        self.adapter=adapter
        self.after_layer=after_layer
        self._active=False

    def train(self, mode=True):
        super().train(mode)
        self.backbone.eval()
        return self

    def forward(self, binder_tokens, target_states,
                binder_structure, graph: InterfaceGraph, target_structure=None):
        if self._active:
            raise RuntimeError("Concurrent hooked ESM forwards forbidden")
        graph.validate()
        if binder_tokens.shape!=(1,graph.n_binder+2):
            raise ValueError("Expected [1,N+2] masked binder tokens")
        if binder_tokens[0,0]!=self.backbone.cls_idx or binder_tokens[0,-1]!=self.backbone.eos_idx:
            raise ValueError("Invalid BOS/EOS")
        self._active=True
        handle=None
        try:
            def hook(module,inputs,output):
                states,attn=output
                updated=self.adapter(states[1:-1,0],target_states,
                                     binder_structure,graph,target_structure)
                return torch.cat((states[:1],updated[:,None,:],states[-1:]),0),attn
            handle=self.backbone.layers[self.after_layer-1].register_forward_hook(hook)
            return self.backbone(binder_tokens)["logits"]
        finally:
            if handle is not None:
                handle.remove()
            self._active=False


def masked_loss(logits,base,labels,mask,*,kl_weight=0.2,guard_weight=0.3):
    idx=mask.nonzero().flatten()
    if idx.numel()==0:
        raise ValueError("No masked residue in protein")
    y=labels[idx]
    z=logits[0,idx+1]
    ce=F.cross_entropy(z,y)
    kl=F.kl_div(z.log_softmax(-1),base[idx].softmax(-1),reduction="batchmean")
    with torch.no_grad():
        original=F.cross_entropy(base[idx],y,reduction="none")
    pred=F.cross_entropy(z,y,reduction="none")
    harm=F.relu(pred-original).square().mean()
    return ce+kl_weight*kl+guard_weight*harm,{"ce":float(ce.detach()),
                                              "kl":float(kl.detach()),
                                              "harm":float(harm.detach())}
