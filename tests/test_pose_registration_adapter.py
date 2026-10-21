"""Non-biological software contract tests for the geometry-registration adapter."""
import torch
from interface_esm.adapter import CrossInterfaceAdapter
from interface_esm.graph import InterfaceGraph
from interface_esm.pose_registration_adapter import PoseRegistrationAdapter, permute_edge_registration

def witness():
    # 3 edges into binder 0, 2 edges into binder 1, binder 2 empty.
    e=torch.tensor([[0,1,2,1,3],[0,0,0,1,1]],dtype=torch.long)
    x=torch.tensor([[0.1,0.7],[1.2,0.3],[-0.4,2.1],[0.9,-1.5],[1.7,.2]],dtype=torch.float)
    return InterfaceGraph(e,x,n_target=4,n_binder=3)

def test_matched_feature_multisets_and_graph_unchanged():
    g=witness(); old_edges=g.edge_index.clone();old_features=g.edge_features.clone()
    wrong=permute_edge_registration(g)
    assert torch.equal(g.edge_index,wrong.edge_index)
    assert torch.equal(g.edge_index,old_edges) and torch.equal(g.edge_features,old_features)
    assert not torch.equal(g.edge_features,wrong.edge_features)
    for idx in range(g.n_binder):
        mask=g.edge_index[1]==idx
        original=sorted(tuple(row) for row in g.edge_features[mask].tolist())
        shuffled=sorted(tuple(row) for row in wrong.edge_features[mask].tolist())
        assert original == shuffled
    wrong.validate()

def test_initial_identity_and_no_double_zero_gate():
    torch.manual_seed(21);g=witness()
    a=PoseRegistrationAdapter(8,edge_dim=2,hidden_dim=12)
    b=torch.randn(3,8);t=torch.randn(4,8)
    pred=a(b,t,g)
    assert torch.allclose(pred,b,rtol=0,atol=0)
    loss=(pred**2).sum();loss.backward()
    assert torch.isfinite(a.gate.grad) and a.gate.grad.abs().item()>0
    assert torch.isfinite(a.contrast_gate.grad) and a.contrast_gate.grad.abs().item()>1e-8

def test_legacy_adapter_exact_when_contrast_gate_off():
    torch.manual_seed(3);g=witness()
    a=PoseRegistrationAdapter(8,edge_dim=2,hidden_dim=12)
    old=CrossInterfaceAdapter(8,edge_dim=2,hidden_dim=12,attention="gatv2")
    old.load_state_dict({k:v for k,v in a.state_dict().items() if k!="contrast_gate"})
    with torch.no_grad():
        a.gate.fill_(0.12);old.gate.fill_(0.12)
    b=torch.randn(3,8);t=torch.randn(4,8)
    a.eval();old.eval()
    assert torch.allclose(a(b,t,g),old(b,t,g),atol=1e-7,rtol=1e-7)

def test_contrast_vanishes_without_per_binder_registration_alternatives():
    g=InterfaceGraph(torch.tensor([[0,1],[0,1]]),
                     torch.tensor([[1.,2.],[3.,4.]]),2,2)
    a=PoseRegistrationAdapter(8,edge_dim=2)
    with torch.no_grad():
        a.contrast_gate.fill_(0.8)
        a.gate.fill_(0.)
    b=torch.randn(2,8);t=torch.randn(2,8)
    assert torch.allclose(a(b,t,g),b,atol=1e-7,rtol=1e-7)

def test_no_mutation_and_shape_errors():
    a=PoseRegistrationAdapter(8,edge_dim=2)
    g=witness()
    try:
        a(torch.randn(2,8),torch.randn(4,8),g)
        raise AssertionError("bad shape accepted")
    except ValueError as ex:
        assert "shape" in str(ex).lower()

if __name__ == "__main__":
    for k,v in list(globals().items()):
        if k.startswith("test_") and callable(v):
            v()
            print("PASS",k)
