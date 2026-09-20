import pytest
import torch
from esm.model.esm2 import ESM2
from interface_esm import CrossInterfaceAdapter, InterfaceESM, build_interface_graph


@pytest.fixture
def case():
    # Real ESM implementation, random tiny weights; no checkpoint/network needed.
    torch.manual_seed(7)
    torch.set_num_threads(1)
    backbone = ESM2(num_layers=3, embed_dim=32, attention_heads=4).eval()
    converter = backbone.alphabet.get_batch_converter()
    binder = converter([("binder", "ACDE")])[2]
    target = converter([("target", "KLM")])[2]
    binder[0, 2] = backbone.mask_idx
    tc = torch.tensor([[0., 0., 0.], [3., 0., 0.], [7., 1., 0.]])
    bc = torch.tensor([[0., 4., 0.], [3., 4., 0.], [7., 4., 0.], [20., 0., 0.]])
    graph = build_interface_graph(tc, bc)
    model = InterfaceESM(backbone, CrossInterfaceAdapter(32, hidden_dim=16), after_layer=1)
    return model, binder, target, graph, tc, bc
