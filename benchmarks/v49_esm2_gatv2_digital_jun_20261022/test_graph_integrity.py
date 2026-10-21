"""Integrity tests for the exploratory digital mutation/partner-graph adapters."""
from __future__ import annotations
import importlib.util
from pathlib import Path
import numpy as np
import torch

ROOT=Path(__file__).resolve().parent

def module(stem):
    path=ROOT/(stem+".py")
    spec=importlib.util.spec_from_file_location(stem,path)
    obj=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj

def test_source_partner_permutation_invariance():
    obj=module("evaluate_partner_gatv2")
    torch.manual_seed(44)
    m=obj.PartnerGATv2(7,6)
    q=torch.randn(1,7)
    k=torch.randn(1,5,7)
    edge=torch.randn(1,5,6)
    profiles=torch.randn(1,5,11)
    p=m(q,k,edge,profiles)
    order=torch.tensor([4,1,3,0,2])
    p2=m(q,k[:,order],edge[:,order],profiles[:,order])
    assert p.shape==(1,11)
    assert torch.allclose(p,p2,atol=1e-6)
    assert torch.isfinite(p).all()

def test_partner_graph_receives_nonzero_gradient():
    obj=module("evaluate_partner_gatv2")
    torch.manual_seed(7)
    m=obj.PartnerGATv2(7,6)
    output=m(torch.randn(2,7),torch.randn(2,5,7),torch.randn(2,5,6),torch.randn(2,5,11))
    output.square().mean().backward()
    for name,par in m.named_parameters():
        assert par.grad is not None,name
        assert torch.isfinite(par.grad).all(),name

def test_only_calibration_positions_reach_new_target_edges():
    obj=module("evaluate_partner_gatv2")
    rng=np.random.default_rng(15)
    profiles=rng.normal(size=(6,23))
    target=rng.normal(size=23)
    a=np.array([1,3,4,5,8,10,12,14,17,18,20,22],dtype=int)
    ed=np.linspace(0,1,8)
    ds=np.linspace(0,2,8)
    fake=np.full(23,12345.0)
    fake[a]=target[a]
    e1=obj.edge_features(0,list(range(6)),profiles,target,a,
                         np.zeros((8,8)),np.zeros((8,8)))
    e2=obj.edge_features(0,list(range(6)),profiles,fake,a,
                         np.zeros((8,8)),np.zeros((8,8)))
    assert np.array_equal(e1,e2),"Non-anchor target outcomes leaked into edge features"

def test_mutation_graph_invariant_to_anchor_permutation():
    obj=module("evaluate_mutation_gatv2")
    torch.manual_seed(15)
    m=obj.MutationGATv2(nfeat=10,nedge=8)
    xq=torch.randn(9,10)
    xa=torch.randn(2,4,10)
    edge=torch.randn(2,9,4,8)
    residual=torch.randn(2,4)
    before=m(xq,xa,edge,residual)
    order=torch.tensor([3,0,2,1])
    after=m(xq,xa[:,order],edge[:,:,order],residual[:,order])
    assert before.shape==(2,9)
    assert torch.allclose(before,after,atol=1e-6)

if __name__ == "__main__":
    for name,func in tuple(globals().items()):
        if name.startswith("test_") and callable(func):
            func()
            print("PASS",name)
    print("ALL GRAPH TESTS PASSED")
