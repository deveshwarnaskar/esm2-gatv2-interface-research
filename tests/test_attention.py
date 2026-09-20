"""A common-neighbor example isolates the GATv2 ranking property.

Unlike comparing two different neighborhoods, this holds keys and edge features
fixed. Expressivity is possible, not guaranteed for all learned weights.
Reference: https://arxiv.org/abs/2105.14491
"""
import torch
from torch.nn import functional as F
from interface_esm import CrossInterfaceAdapter


def test_gatv2_can_reverse_ranking_with_query_while_gat_cannot():
    layer = CrossInterfaceAdapter(dim=2, edge_dim=2, hidden_dim=2)
    with torch.no_grad():
        layer.query.weight.copy_(torch.eye(2))
        layer.key.weight.copy_(torch.eye(2))
        layer.score.weight.fill_(1)
        layer.edge.weight.zero_()
    queries = torch.tensor([[-3., 0.], [0., -3.]])
    keys = torch.tensor([[2., 0.], [0., 1.]])
    joint = layer.query(queries)[:, None] + layer.key(keys)[None, :]
    v2 = layer.score(F.leaky_relu(joint, 0.2)).squeeze(-1)
    gat = F.leaky_relu(layer.score(joint).squeeze(-1), 0.2)
    assert v2.argmax(-1).tolist() == [1, 0]
    assert gat.argmax(-1).tolist() == [0, 0]
