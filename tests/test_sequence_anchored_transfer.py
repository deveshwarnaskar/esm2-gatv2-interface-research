import importlib.util
from pathlib import Path
import numpy as np
import pytest
from interface_esm.sequence_anchored_transfer import transfer_landscape
ROOT=Path(__file__).resolve().parents[1]
def v36():
    spec=importlib.util.spec_from_file_location('sact_reference',ROOT/'audit_sources/v35_v36/experiments/run_v36_sact_jun.py')
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m

def test_matches_literal_v36_raw_operator():
    Y=np.random.default_rng(27).normal(size=(5,30));a=np.arange(12);src=np.arange(4);D=np.random.default_rng(5).uniform(size=(5,5))
    reference=v36().predict_sact((10.,4.),Y,4,{'src':src,'anchors':tuple(a)},D)
    pred,w=transfer_landscape(Y[src],a,Y[4,a],D[4,src],tau=10.,beta=4.)
    np.testing.assert_array_equal(pred,reference)
    assert abs(w.sum()-1)<1e-15 and np.all(w>=0)

def test_raw_centering_difference_is_retained():
    X=np.array([[1.,2.,0.],[11.,12.,10.]])
    pred,_=transfer_landscape(X,[0,1],[1.,2.],[0.,0.],tau=1.,beta=0.)
    assert pred[2]<1e-40

def test_only_requested_calibration_entries_control_weights():
    X=np.array([[1.,2.,3.],[1.,3.,10.]])
    _,w=transfer_landscape(X,[0,1],[1.,2.],[0.,.5],tau=1.,beta=2.)
    changed=X.copy();changed[:,2]*=1e5
    _,other=transfer_landscape(changed,[0,1],[1.,2.],[0.,.5],tau=1.,beta=2.)
    np.testing.assert_array_equal(w,other)

def test_zero_beta_removes_sequence_dependence():
    X=np.array([[0.,0.,1.],[0.,0.,2.]])
    a=transfer_landscape(X,[0,1],[0.,0.],[0.,1.],tau=1.,beta=0.)
    b=transfer_landscape(X,[0,1],[0.,0.],[1.,0.],tau=1.,beta=0.)
    np.testing.assert_array_equal(a[0],b[0])

def test_sequence_prior_changes_weights_at_equal_raw_mismatch():
    X=np.array([[0.,0.,1.],[0.,0.,2.]])
    _,w=transfer_landscape(X,[0,1],[0.,0.],[0.,1.],tau=1.,beta=4.)
    assert w[0]>w[1]

@pytest.mark.parametrize('idx,y,d,tau,beta',[
 ([0,0],[1.,1.],[0.,0.],1.,0.),([.5],[1.],[0.,0.],1.,0.),
 ([4],[1.],[0.,0.],1.,0.),([0],[1.],[0.,2.],1.,0.),
 ([0],[1.],[0.,0.],0.,0.),([0],[1.],[0.,0.],1.,-1.),
 ([0],[float('nan')],[0.,0.],1.,0.),([0],[1.],[0.],1.,0.)])
def test_rejects_invalid_access_and_inputs(idx,y,d,tau,beta):
    with pytest.raises(ValueError):transfer_landscape(np.ones((2,3)),idx,y,d,tau=tau,beta=beta)

def test_partner_bootstrap_does_not_fix_partners():
    p=ROOT/'research/exact_sact_sh3_20261010/run.py'
    spec=importlib.util.spec_from_file_location('exact_sh3_run',p);run=importlib.util.module_from_spec(spec);spec.loader.exec_module(run)
    b=run.bootstrap(np.arange(8,dtype=float))
    assert b['unit']=='held-out partner' and b['ci95'][0]<3.5<b['ci95'][1]
