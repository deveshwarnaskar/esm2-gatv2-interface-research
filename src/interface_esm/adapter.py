"""One readable graph layer with matched GAT / GATv2 / mean ablations.

Start with Brody et al., 'How Attentive are Graph Attention Networks?':
https://arxiv.org/abs/2105.14491 and https://github.com/tech-srl/how_attentive_are_gats
Compare PyG's implementation at:
https://github.com/pyg-team/pytorch_geometric/blob/master/torch_geometric/nn/conv/gatv2_conv.py

Prerequisites: nn.Linear, softmax, broadcasting, residual connections, gradients.
This is an independently written, single-head bipartite implementation. Moving
the scalar attention projection outside LeakyReLU is the GATv2 distinction.
Edge-conditioned VALUES are an explicit extension, shared by our ablations.
"""

import torch
from torch import Tensor, nn
from torch.nn import functional as F
from .graph import InterfaceGraph


class CrossInterfaceAdapter(nn.Module):
    """Update binder states [Nb,D] using fixed target states [Nt,D].

    The trainable scalar gate starts at zero, so h' = h + tanh(gate)*delta
    initially reproduces ESM-2. Unlike sigmoid(0), tanh(0) is exactly zero.
    Do NOT zero-initialize the output projection as well: doing both blocks
    the first-step gradient for the gate. At step one only the gate may learn;
    subsequent steps can update message weights. This is tested explicitly.

    Softmax is separately normalized over incoming target neighbors for EACH
    receiving binder residue. Loops keep this visible to beginners; this is
    intentionally a small reference implementation, not an optimized kernel.
    """

    def __init__(self, dim: int, edge_dim: int = 16, hidden_dim: int = 64,
                 attention: str = "gatv2"):
        super().__init__()
        if attention not in {"gat", "gatv2", "mean"}:
            raise ValueError("attention must be gat, gatv2 or mean")
        self.attention = attention
        self.query = nn.Linear(dim, hidden_dim, bias=False)
        self.key = nn.Linear(dim, hidden_dim, bias=False)
        self.edge = nn.Linear(edge_dim, hidden_dim, bias=False)
        self.score = nn.Linear(hidden_dim, 1, bias=False)
        self.value = nn.Linear(dim, hidden_dim, bias=False)
        self.edge_value = nn.Linear(edge_dim, hidden_dim, bias=False)
        self.output = nn.Linear(hidden_dim, dim, bias=False)
        self.gate = nn.Parameter(torch.zeros(()))

    def forward(self, binder: Tensor, target: Tensor, graph: InterfaceGraph) -> Tensor:
        """Return binder states; never modify target or input tensors in place.

        Edge values allow even a one-neighbor node to use distance: with only
        attention-score conditioning its softmax would always equal one.
        Empty-neighborhood rows get zero messages and hence an exact identity.
        """
        graph.validate()
        if binder.shape != (graph.n_binder, self.query.in_features):
            raise ValueError("Binder state shape does not match graph/model")
        if target.shape != (graph.n_target, self.key.in_features):
            raise ValueError("Target state shape does not match graph/model")
        if graph.edge_features.shape[1] != self.edge.in_features:
            raise ValueError("RBF dimension does not match adapter")
        if graph.edge_features.device != binder.device or target.device != binder.device:
            raise ValueError("States and graph must be on the same device")
        src, dst = graph.edge_index
        edges = graph.edge_features.to(binder.dtype)
        joint = self.query(binder)[dst] + self.key(target)[src] + self.edge(edges)
        if self.attention == "gatv2":
            scores = self.score(F.leaky_relu(joint, negative_slope=0.2)).squeeze(-1)
        elif self.attention == "gat":
            scores = F.leaky_relu(self.score(joint).squeeze(-1), negative_slope=0.2)
        else:
            scores = joint.new_zeros(len(src))
        values = self.value(target)[src] + self.edge_value(edges)
        messages = []
        for i in range(graph.n_binder):
            incoming = dst == i
            if incoming.any():
                weights = scores[incoming].softmax(dim=0)
                messages.append((weights[:, None] * values[incoming]).sum(dim=0))
            else:
                messages.append(binder.new_zeros(self.value.out_features))
        delta = self.output(torch.stack(messages))
        return binder + self.gate.tanh() * delta
