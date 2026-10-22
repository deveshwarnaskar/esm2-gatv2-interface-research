import copy
from types import SimpleNamespace
import numpy as np
import pytest
import torch
from interface_esm.graph import InterfaceGraph
from interface_esm.model import load_small_esm2
from interface_esm.v49_contact_response import (
 ContactResponseModel,PolicyEvidencePanel,policy_panel,crossfit_feature_reliability)

def test_source_reliability_excludes_invisible_anchor_outcomes():
 p=np.array([[0.,1.,2.],[1.,2.,3.]])
 y=p+.2;m=np.array([[False,True,True],[False,True,True]])
 a=crossfit_feature_reliability(p,y,m,1.)
 y[:,0]=100000
 b=crossfit_feature_reliability(p,y,m,1.)
 np.testing.assert_array_equal(a,b)
 assert a[0]==0 and np.all((a>=0)&(a<=1))

def test_target_panel_accepts_only_calibration_and_validates_shape():
 policy=SimpleNamespace(anchors=(0,),gate={"eligible":True},chosen={"family":"SACT"})
 panel=policy_panel("AC",[(0,"A","C"),(1,"C","D")],[.1,.2],[.8,.6],policy,[.1],1.)
 assert panel.context[1]==1 and panel.reliability[0]==pytest.approx(.8)
 with pytest.raises(ValueError):
  policy_panel("AC",[(0,"A","C"),(1,"C","D")],[.1,.2],[.8,.6],policy,[.1,.2],1.)

@pytest.fixture(scope="module")
def data():
 torch.set_num_threads(2);torch.manual_seed(8)
 b,a=load_small_esm2();b.requires_grad_(False).eval()
 conv=a.get_batch_converter();_,_,bt=conv([("reference","ACD")]);_,_,tt=conv([("partner","EF")])
 with torch.no_grad():
  base=b(bt,repr_layers=[6])["representations"][6][0,1:-1]
  target=b(tt,repr_layers=[3])["representations"][3][0,1:-1]
 g=InterfaceGraph(torch.tensor([[0,1,0],[0,1,2]]),torch.randn(3,16),2,3)
 panel=PolicyEvidencePanel(torch.randn(3,20),torch.ones(3,20,dtype=torch.bool),torch.ones(3)*.8,torch.tensor([1.,1.,.2]))
 pos=torch.arange(3);mut=torch.tensor([a.get_idx(c) for c in "DEF"]);wt=bt[0,1:-1]
 return b,bt,target,g,panel,pos,mut,wt,base,torch.tensor([.2,.3,.4])

@pytest.mark.parametrize("arm",["internal","graph_only","late_fusion"])
def test_zero_reliability_exact_fallback(data,arm):
 b,bt,t,g,p,pos,mut,wt,base,v=data
 net=ContactResponseModel(b,arm)
 with torch.no_grad():
  net.adapter.gate.fill_(.1);net.adapter.evidence_residual_gate.fill_(.1);net.late_gate.fill_(.1)
 zero=PolicyEvidencePanel(p.scores,p.available,torch.zeros(3),p.context)
 out=net(bt,t,g,zero,pos,mut,wt,base,v)
 assert torch.equal(out,v)

def test_no_contacts_exact_fallback_with_available_evidence(data):
 b,bt,t,g,p,pos,mut,wt,base,v=data
 net=ContactResponseModel(b,"internal")
 with torch.no_grad():net.adapter.gate.fill_(.2);net.adapter.evidence_residual_gate.fill_(.2)
 empty=InterfaceGraph(torch.empty(2,0,dtype=torch.long),torch.empty(0,16),2,3)
 assert torch.equal(net(bt,t,empty,p,pos,mut,wt,base,v),v)

def test_response_objective_trains_graph_and_internal_evidence(data):
 b,bt,t,g,p,pos,mut,wt,base,v=data
 net=ContactResponseModel(b,"internal")
 with torch.no_grad():net.adapter.gate.fill_(.1);net.adapter.evidence_residual_gate.fill_(.1)
 out=net(bt,t,g,p,pos,mut,wt,base,v)
 (out-torch.tensor([.6,.8,.1])).square().mean().backward()
 for param in [net.adapter.key.weight,net.adapter.response_embed.weight,net.adapter.policy_embed.weight,net.adapter.contact_evidence.weight]:
  assert param.grad is not None and torch.isfinite(param.grad).all() and param.grad.abs().sum()>0
 assert all(param.grad is None for param in b.parameters())
 assert len(b.layers[2]._forward_hooks)==0

def test_internal_evidence_changes_response_with_one_neighbor(data):
 b,bt,t,g,p,pos,mut,wt,base,v=data
 net=ContactResponseModel(b,"internal")
 with torch.no_grad():net.adapter.gate.fill_(.1);net.adapter.evidence_residual_gate.fill_(.1)
 changed=PolicyEvidencePanel(p.scores.flip(1),p.available,p.reliability,torch.tensor([0.,0.,.9]))
 a=net(bt,t,g,p,pos,mut,wt,base,v);c=net(bt,t,g,changed,pos,mut,wt,base,v)
 assert not torch.equal(a,c)

def test_residual_calibration_is_anchor_only_and_shrinks():
 from interface_esm.v49_contact_response import calibrate_response_residual
 b=np.array([0.,1.,2.,3.]);n=b+np.array([.5,.8,10.,20.])
 a,control,meta=calibrate_response_residual(b,n,[0,1],[.2,1.3],1.)
 assert 0<=meta["alpha"]<=1
 np.testing.assert_allclose(control,b+.25)
 # Hidden outcome values cannot affect this API: it accepts only two anchors.
 with pytest.raises(ValueError):
  calibrate_response_residual(b,n,[0,1],[.2,1.3,999.,-999.],1.)
 same,_,m=calibrate_response_residual(b,b,[0,1],[.2,1.3],1.)
 assert m["alpha"]==0
 np.testing.assert_allclose(same,control)
