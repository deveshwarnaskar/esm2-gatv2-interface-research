"""Software-only checks for V49 -> internal GATv2 -> frozen ESM-2.

No real target-binder validation or biological effectiveness conclusions.
"""
from __future__ import annotations
import numpy as np
import torch
from interface_esm.graph import InterfaceGraph
from interface_esm.adapter import CrossInterfaceAdapter
from interface_esm.v49_internal_adapter import (
    AA_ORDER, V49InternalGATv2, V49ResponsePanel,
    V49ConditionedInterfaceESM, panel_from_v49_predictions,
)


def graph():
    idx=torch.tensor([[0,1,2,0,2,3,1,3],
                      [0,0,0,1,1,1,2,2]],dtype=torch.long)
    return InterfaceGraph(idx,torch.rand(len(idx[0]),16),4,3)


def response():
    return panel_from_v49_predictions(
        "FGH",[(0,"F","A"),(0,"F","C"),(1,"G","A"),(2,"H","W")],
        [0.3,-1.1,2.0,0.6]
    )


def test_exact_mapping_and_missingness():
    p=response()
    assert p.scores.shape==(3,20) and p.available.shape==(3,20)
    assert p.available.sum().item()==4
    assert not p.available[0,AA_ORDER.index("W")]
    try:
        panel_from_v49_predictions("FGH",[(1,"A","V")],[0.3])
    except ValueError as ex:
        assert "WT identity" in str(ex)
    else:
        raise AssertionError("Mismatched wildtype accepted")
    try:
        panel_from_v49_predictions("FGH",[(0,"F","A"),(0,"F","A")],[.1,.2])
    except ValueError as ex:
        assert "Duplicate" in str(ex)
    else:
        raise AssertionError("Duplicate identity accepted")


def test_initial_identity_and_gradient_paths():
    torch.manual_seed(4)
    b=torch.randn(3,12)
    t=torch.randn(4,12)
    g=graph()
    m=V49InternalGATv2(12)
    prediction=m(b,t,g,response())
    assert torch.equal(prediction,b)
    prediction.square().sum().backward()
    assert m.gate.grad is not None and m.gate.grad.abs().item()>0
    assert m.response_hidden_gate.grad is not None
    assert m.response_hidden_gate.grad.abs().item()>0


def test_zero_response_fallback_matches_legacy():
    torch.manual_seed(12)
    m=V49InternalGATv2(12)
    old=CrossInterfaceAdapter(12)
    old.load_state_dict({k:v for k,v in m.state_dict().items()
                         if k in old.state_dict()})
    with torch.no_grad():
        m.gate.fill_(.4)
        old.gate.fill_(.4)
        m.attention_condition_gate.fill_(.5)
        m.response_hidden_gate.fill_(.8)
    b,t,g=torch.randn(3,12),torch.randn(4,12),graph()
    absent=V49ResponsePanel(torch.zeros(3,20),
                            torch.zeros(3,20,dtype=torch.bool))
    assert torch.allclose(m(b,t,g,None),old(b,t,g),atol=1e-6)
    assert torch.allclose(m(b,t,g,absent),old(b,t,g),atol=1e-6)


def test_v49_modulates_graph_attention_and_esm_hidden_branch_independently():
    torch.manual_seed(18)
    b,t,g=torch.randn(3,12),torch.randn(4,12),graph()
    p=response()
    other=V49ResponsePanel(p.scores.flip(-1).clone(),p.available.flip(-1).clone())
    m=V49InternalGATv2(12)
    with torch.no_grad():
        m.gate.fill_(.75)
        m.attention_condition_gate.fill_(.8)
        m.response_hidden_gate.zero_()
    left=m(b,t,g,p); right=m(b,t,g,other)
    assert (left-right).abs().max().item()>1e-7, "V49 did not reach GATv2 logits"
    with torch.no_grad():
        m.gate.zero_()
        m.response_hidden_gate.fill_(.8)
    left=m(b,t,g,p); right=m(b,t,g,other)
    assert (left-right).abs().max().item()>1e-6, "V49 did not reach ESM hidden states"


def test_real_frozen_esm2_8m_hook_and_mask_leak_guard():
    import esm
    torch.manual_seed(17)
    backbone,alphabet=esm.pretrained.esm2_t6_8M_UR50D()
    model=V49ConditionedInterfaceESM(
       backbone,V49InternalGATv2(backbone.embed_dim),after_layer=3
    )
    convert=alphabet.get_batch_converter()
    _,_,target_tok=convert([("t","ACDE")])
    _,_,binder_tok=convert([("b","FGH")])
    g=graph()
    m=response()
    with torch.no_grad():
        baseline=model(binder_tok,target_tok,g)
        original=backbone(binder_tok)["logits"]
        assert torch.allclose(baseline,original,atol=1e-6)
        model.adapter.response_hidden_gate.fill_(.85)
        conditioned=model(binder_tok,target_tok,g,m)
        assert conditioned.shape==baseline.shape
        assert (conditioned-baseline).abs().max().item()>1e-7
        # Native masked residue cannot receive V49 features at same position.
        masked=binder_tok.clone()
        masked[0,1]=alphabet.mask_idx
        try:
            model(masked,target_tok,g,m)
        except ValueError as ex:
            assert "leak" in str(ex).lower()
        else:
            raise AssertionError("Masked-position V49 leakage was not blocked")
        assert model._active is False
        no_site=V49ResponsePanel(m.scores.clone(),m.available.clone())
        no_site.scores[0,:]=0
        no_site.available[0,:]=False
        model(masked,target_tok,g,no_site)


def test_frozen_v49_operator_maps_into_panel():
    from v49_ra_sact_reference import fit_source_policy,predict_unseen_target
    torch.manual_seed(13)
    reference="ACDEFGHIKLMNPQR"
    rng=np.random.default_rng(13)
    # Explicitly synthetic: 4 source measurement panels, 15 mutations.
    Y=rng.normal(0,.7,(4,15))
    policy=fit_source_policy(Y,["ACDEF","ACDEG","ACDEH","ACDEI"],
                             gate_permutations=64,gate_seed=13)
    target=rng.normal(0,.7,15)
    cal=target[np.asarray(policy.anchors,dtype=int)]
    predicted=predict_unseen_target(policy,Y,"ACDEK",cal)
    mutations=[]
    for i,wt in enumerate(reference):
        alt=next(a for a in AA_ORDER if a!=wt)
        mutations.append((i,wt,alt))
    panel=panel_from_v49_predictions(reference,mutations,predicted)
    assert panel.available.sum().item()==15
    assert torch.isfinite(panel.scores).all()


def test_real_esm2_graph_attention_path_and_trainable_response_gate():
    import esm
    torch.manual_seed(22)
    backbone,alphabet=esm.pretrained.esm2_t6_8M_UR50D()
    model=V49ConditionedInterfaceESM(backbone,V49InternalGATv2(backbone.embed_dim),3)
    convert=alphabet.get_batch_converter()
    _,_,t=convert([("target","ACDE")])
    _,_,b=convert([("binder","FGH")])
    g=graph()
    p=response()
    other=V49ResponsePanel(p.scores.flip(-1).clone(),p.available.flip(-1).clone())
    # V49 attention modulation reaches the REAL ESM Transformer via the hook.
    with torch.no_grad():
        model.adapter.gate.fill_(.6)
        model.adapter.attention_condition_gate.fill_(.8)
        model.adapter.response_hidden_gate.zero_()
        x=model(b,t,g,p)
        y=model(b,t,g,other)
    assert (x-y).abs().max().item()>1e-7
    # When the response hidden gate is nonzero, backprop reaches its tensor
    # while the official ESM backbone remains frozen.
    with torch.no_grad():
        model.adapter.gate.zero_()
        model.adapter.response_hidden_gate.fill_(.4)
    model.train()
    logits=model(b,t,g,p)
    logits.float().square().mean().backward()
    assert model.adapter.response_hidden.weight.grad is not None
    assert model.adapter.response_hidden.weight.grad.abs().sum().item()>0
    assert all(param.grad is None for param in model.backbone.parameters())


if __name__=="__main__":
    for name,fn in tuple(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
            print("PASS",name,flush=True)
    print("ALL INTERNAL INTEGRATION SOFTWARE TESTS PASSED",flush=True)