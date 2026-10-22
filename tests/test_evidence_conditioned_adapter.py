"""V52 non-Lego internal evidence coupling software checks.

Includes pretrained official ESM-2, but graph edges are controlled examples.
Not a measured binding-function experiment.
"""
from __future__ import annotations
import torch
from interface_esm.graph import InterfaceGraph
from interface_esm.adapter import CrossInterfaceAdapter
from interface_esm.v49_internal_adapter import (
    V49ConditionedInterfaceESM,panel_from_v49_predictions,V49ResponsePanel)
from interface_esm.evidence_conditioned_adapter import (
    EvidenceResponsePanel,EvidenceConditionedGATv2)

def graph():
    return InterfaceGraph(
        torch.tensor([[0,1,2,0,2,3,1,3],[0,0,0,1,1,1,2,2]],dtype=torch.long),
        torch.rand(8,16),4,3)

def panel(reliability=(1.,1.,1.)):
    p=panel_from_v49_predictions("FGH",
        [(0,"F","A"),(0,"F","C"),(1,"G","A"),(2,"H","W")],
        [.3,-1.1,2.,.6])
    return EvidenceResponsePanel(p.scores,p.available,torch.tensor(reliability))

def legacy(m):
    old=CrossInterfaceAdapter(m.query.in_features,
         m.edge.in_features,m.query.out_features,attention="gatv2")
    old.load_state_dict({k:v for k,v in m.state_dict().items() if k in old.state_dict()})
    return old

def test_exact_identity_initialization_and_trainable_gate():
    torch.manual_seed(11)
    m=EvidenceConditionedGATv2(12)
    b,t,g=torch.randn(3,12),torch.randn(4,12),graph()
    out=m(b,t,g,panel())
    assert torch.equal(out,b)
    out.square().sum().backward()
    assert m.evidence_residual_gate.grad is not None
    assert m.evidence_residual_gate.grad.abs().item()>1e-9
    assert m.gate.grad is not None and m.gate.grad.abs().item()>0

def test_missing_data_and_confidence_zero_exact_original():
    torch.manual_seed(17)
    m=EvidenceConditionedGATv2(12)
    with torch.no_grad():
        m.gate.fill_(.4);m.evidence_residual_gate.fill_(.8)
    old=legacy(m)
    b,t,g=torch.randn(3,12),torch.randn(4,12),graph()
    no=panel((0.,0.,0.))
    p=panel()
    absent=EvidenceResponsePanel(torch.zeros_like(p.scores),
                  torch.zeros_like(p.available),torch.ones_like(p.reliability))
    baseline=old(b,t,g)
    assert torch.allclose(m(b,t,g,no),baseline,atol=1e-7,rtol=0)
    assert torch.allclose(m(b,t,g,absent),baseline,atol=1e-7,rtol=0)
    assert torch.allclose(m(b,t,g,None),baseline,atol=1e-7,rtol=0)

def test_no_contact_does_not_let_response_bypass_graph():
    torch.manual_seed(21)
    m=EvidenceConditionedGATv2(12)
    with torch.no_grad():
        m.gate.fill_(.7);m.evidence_residual_gate.fill_(.8)
    b,t=torch.randn(3,12),torch.randn(4,12)
    empty=InterfaceGraph(torch.zeros((2,0),dtype=torch.long),
                         torch.zeros((0,16)),4,3)
    q=panel()
    assert torch.allclose(m(b,t,empty,q),b,atol=0,rtol=0)

def test_one_neighbor_edge_value_carries_evidence():
    torch.manual_seed(22)
    m=EvidenceConditionedGATv2(12)
    with torch.no_grad():
        m.gate.fill_(.3);m.evidence_residual_gate.fill_(.9)
    g=InterfaceGraph(torch.tensor([[0,1,2],[0,1,2]],dtype=torch.long),
                     torch.rand(3,16),3,3)
    b,t=torch.randn(3,12),torch.randn(3,12)
    q=panel()
    alt=EvidenceResponsePanel(q.scores.flip(-1).clone(),
                             q.available.flip(-1).clone(),q.reliability)
    assert (m(b,t,g,q)-m(b,t,g,alt)).abs().max().item()>1e-7

def test_pose_contact_changes_evidence_conditioning():
    torch.manual_seed(33)
    m=EvidenceConditionedGATv2(12)
    with torch.no_grad():
        m.gate.fill_(.5);m.evidence_residual_gate.fill_(.8)
    g=graph()
    other=InterfaceGraph(g.edge_index,g.edge_features.flip(0).clone(),
                         g.n_target,g.n_binder)
    b,t=torch.randn(3,12),torch.randn(4,12)
    q=panel()
    effect1=m(b,t,g,q)-m(b,t,g,panel((0.,0.,0.)))
    effect2=m(b,t,other,q)-m(b,t,other,panel((0.,0.,0.)))
    assert (effect1-effect2).abs().max().item()>1e-7

def test_untrusted_panel_fails_closed():
    m=EvidenceConditionedGATv2(12)
    b,t,g=torch.randn(3,12),torch.randn(4,12),graph()
    p=panel()
    for conf in [(-.1,0.,1.),(1.1,1.,1.),(float("nan"),1.,1.)]:
        x=EvidenceResponsePanel(p.scores,p.available,torch.tensor(conf))
        try:m(b,t,g,x)
        except ValueError:pass
        else:raise AssertionError("invalid reliability accepted")
    try:m(b,t,g,V49ResponsePanel(p.scores,p.available))
    except TypeError:pass
    else:raise AssertionError("unvalidated response without reliability accepted")

def test_residual_gate_off_legacy_exact():
    torch.manual_seed(35)
    m=EvidenceConditionedGATv2(12)
    with torch.no_grad():
        m.gate.fill_(.7);m.evidence_residual_gate.zero_()
    b,t,g=torch.randn(3,12),torch.randn(4,12),graph()
    assert torch.equal(m(b,t,g,panel()),legacy(m)(b,t,g))

def test_real_pretrained_esm_uses_internal_contact_only_branch():
    import esm
    torch.manual_seed(36)
    backbone,alphabet=esm.pretrained.esm2_t6_8M_UR50D()
    model=V49ConditionedInterfaceESM(backbone,
           EvidenceConditionedGATv2(backbone.embed_dim),after_layer=3)
    batch=alphabet.get_batch_converter()
    _,_,b=batch([("binder","FGH")])
    _,_,t=batch([("target","ACDE")])
    g=graph()
    p=panel()
    with torch.no_grad():
        native=model(b,t,g)
        baseline=backbone(b)["logits"]
        assert torch.allclose(native,baseline,atol=1e-6)
        model.adapter.evidence_residual_gate.fill_(.9)
        changed=model(b,t,g,p)
        no=model(b,t,g,panel((0.,0.,0.)))
        assert (changed-no).abs().max().item()>1e-7
        assert torch.allclose(no,baseline,atol=1e-6)
        assert model._active is False

def test_real_pretrained_esm_backprop_evidence_gate():
    import esm
    torch.manual_seed(37)
    backbone,alphabet=esm.pretrained.esm2_t6_8M_UR50D()
    model=V49ConditionedInterfaceESM(backbone,
           EvidenceConditionedGATv2(backbone.embed_dim),after_layer=3)
    batch=alphabet.get_batch_converter()
    _,_,b=batch([("binder","FGH")])
    _,_,t=batch([("target","ACDE")])
    model.train()
    logits=model(b,t,graph(),panel())
    logits.float().square().mean().backward()
    m=model.adapter
    assert m.evidence_residual_gate.grad is not None
    assert m.evidence_residual_gate.grad.abs().item()>1e-10
    assert all(x.grad is None for x in model.backbone.parameters())

if __name__=="__main__":
    for name,fn in list(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
            print("PASS",name,flush=True)
    print("V52 INTERNAL CAUSALITY SOFTWARE CHECKS PASSED",flush=True)
