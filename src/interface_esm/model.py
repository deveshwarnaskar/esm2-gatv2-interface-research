"""Insert the graph computation BETWEEN real ESM-2 Transformer blocks.

Read the original forward pass alongside this file:
https://github.com/facebookresearch/esm/blob/main/esm/model/esm2.py
Then read esm/modules.py (TransformerLayer) and esm/multihead_attention.py.
Paper: https://doi.org/10.1126/science.ade2574

We call the upstream forward pass instead of duplicating token dropout, rotary
positions, layer normalization or the tied LM head. A temporary PyTorch forward
hook replaces ONE intermediate layer output, so later ESM layers and its original
LM head actually consume the graph-conditioned states. A hook is a callback
which may replace a module's output; it is not a downstream prediction head.
"""

import torch
from torch import Tensor, nn
from .adapter import CrossInterfaceAdapter
from .graph import InterfaceGraph


def load_small_esm2():
    """Download/cache official esm2_t6_8M_UR50D weights (~8M parameters).

    The dependency is fair-esm==2.0.0, imported as `esm`. ESMC's newer `esm`
    distribution shares this import name; run ESMC in a separate environment.
    Downloads happen only when explicitly calling this function, never on import.
    """
    import esm
    return esm.pretrained.esm2_t6_8M_UR50D()


class InterfaceESM(nn.Module):
    """Frozen ESM-2 plus one adapter after `after_layer` (ONE-based, default 3).

    MVP contract: one unpadded target and binder, separately tokenized with BOS
    and EOS. Encode target independently to keep it fixed context. Binder labels
    must already be masked BEFORE any forward pass; hidden states computed from
    the unmasked binder would leak the answer. Both chains use shared frozen
    ESM-2 weights; the target has no access to binder sequence or hidden states.

    Do not wrap training forward in no_grad: frozen later layers still need to
    propagate derivatives back into the adapter. Only target encoding is detached.
    This eager reference uses temporary hooks: no concurrent/shared-backbone
    forwards, torch.compile, distributed wrapper or activation checkpointing.
    Use a separate model instance per worker. Hooks are removed even on failure.
    """

    def __init__(self, backbone: nn.Module, adapter: CrossInterfaceAdapter,
                 after_layer: int = 3, context: str = "target"):
        super().__init__()
        if not 1 <= after_layer < backbone.num_layers:
            raise ValueError("Insert between layers, leaving at least one later layer")
        if context not in {"target", "binder"}:
            raise ValueError("context must be target or binder")
        if adapter.query.in_features != backbone.embed_dim:
            raise ValueError("Adapter width must equal ESM hidden width")
        self.backbone = backbone.requires_grad_(False).eval()
        self.adapter = adapter
        self.after_layer = after_layer
        self.context = context
        self._active = False

    def train(self, mode: bool = True):
        """Train the adapter while keeping the frozen backbone deterministic."""
        super().train(mode)
        self.backbone.eval()
        return self

    def _validate_tokens(self, tokens: Tensor, n_residues: int, allow_mask: bool):
        if tokens.dtype != torch.long or tokens.shape != (1, n_residues + 2):
            raise ValueError("Expected one unpadded chain [1, residues+2] with BOS/EOS")
        if tokens[0, 0] != self.backbone.cls_idx or tokens[0, -1] != self.backbone.eos_idx:
            raise ValueError("BOS/EOS boundary tokens are required")
        allowed = [self.backbone.alphabet.get_idx(a) for a in "ACDEFGHIKLMNPQRSTVWY"]
        if allow_mask:
            allowed.append(self.backbone.mask_idx)
        if not torch.isin(tokens[0, 1:-1], tokens.new_tensor(allowed)).all():
            raise ValueError("Residues must be canonical amino acids (or binder MASK)")

    def forward(self, binder_tokens: Tensor, target_tokens: Tensor,
                graph: InterfaceGraph) -> Tensor:
        """Return [1,Nb+2,vocabulary] ESM logits, including boundary tokens.

        Graph indices exclude BOS/EOS. Direct intervention modifies residue rows
        only; later self-attention can legitimately alter boundary logits as well.
        context='binder' supports an explicitly labelled intra-chain structural
        ablation; its graph must index binder -> binder, not target -> binder.
        """
        if self._active:
            raise RuntimeError("Concurrent/reentrant forward is unsupported")
        graph.validate()
        self._validate_tokens(binder_tokens, graph.n_binder, allow_mask=True)
        n_target = target_tokens.shape[1] - 2 if target_tokens.ndim == 2 else 0
        self._validate_tokens(target_tokens, n_target, allow_mask=False)
        if self.context == "target" and graph.n_target != n_target:
            raise ValueError("Target residues do not match graph")
        if self.context == "binder" and graph.n_target != graph.n_binder:
            raise ValueError("Intra-chain comparator requires a binder -> binder graph")
        self._active = True
        handle = None
        try:
            self.backbone.eval()
            if self.context == "target":
                with torch.no_grad():
                    encoded = self.backbone(target_tokens, repr_layers=[self.after_layer])
                    target = encoded["representations"][self.after_layer][0, 1:-1]

            def intervene(module, inputs, output):
                # Upstream ESM layers use [tokens,batch,hidden], not batch first.
                states, attention = output
                binder = states[1:-1, 0]
                source = target if self.context == "target" else binder
                updated = self.adapter(binder, source, graph)
                states = torch.cat((states[:1], updated[:, None, :], states[-1:]), dim=0)
                return states, attention

            handle = self.backbone.layers[self.after_layer - 1].register_forward_hook(intervene)
            return self.backbone(binder_tokens)["logits"]
        finally:
            if handle is not None:
                handle.remove()
            self._active = False
