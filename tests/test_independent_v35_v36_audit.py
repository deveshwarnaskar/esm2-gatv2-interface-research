import importlib.util
from pathlib import Path
import numpy as np
import pytest
P=Path(__file__).resolve().parents[1]/'audit_sources/v35_v36/audit.py'
spec=importlib.util.spec_from_file_location('independent_audit',P)
audit=importlib.util.module_from_spec(spec);spec.loader.exec_module(audit)
m=audit.module('run_v36_sact_jun')

def context(Y):return {'src':np.array([0,1]),'anchors':(0,1),'eval_idx':np.array([2]),'mu':Y[:2].mean(axis=0)}

def test_beta_zero_is_not_v25_control():
    proof=audit.operator_counterexample()
    assert proof['V25_query_prediction']==5.
    assert proof['V36_beta0_query_prediction']<1e-40
    assert proof['difference']==5.

def test_centered_vs_raw_distance_decomposition():
    Y=np.array([[1.,2.,0.],[11.,12.,10.],[1.,2.,999.]])
    ctx=context(Y);a=np.array(ctx['anchors']);s=ctx['src']
    raw=((Y[s][:,a]-Y[2,a])**2).mean(axis=1)
    centered=m.v25.calibration_mse(Y,Y[2],ctx)
    np.testing.assert_allclose(raw,centered+(Y[s][:,a].mean(axis=1)-Y[2,a].mean())**2)

def test_effective_temperature_grid_mismatch():
    old={p for k,p in m.v25.SIMPLE_CANDIDATES if k=='SOFTMAX'}
    new={1/t for t in m.TAUS}
    assert old=={.1,1.,10.,100.} and new=={.01,.1,1.,10.} and old!=new

def test_query_outcomes_do_not_change_source_predictions():
    Y=np.array([[1.,2.,0.],[11.,12.,10.],[1.,2.,999.]])
    ctx=context(Y);D=np.array([[0.,.2,.3],[.2,0.,.1],[.3,.1,0.]])
    pred=m.predict_sact((1.,4.),Y,2,ctx,D)
    changed=Y.copy();changed[2,2]=-1e8
    np.testing.assert_array_equal(pred,m.predict_sact((1.,4.),changed,2,ctx,D))

def test_training_only_anchor_selection():
    Y=np.random.default_rng(5).normal(size=(5,30))
    ctx=m.v25.simple_context(Y,[0,1,2,3]);other=Y.copy();other[4]=np.arange(30)*1e6
    assert ctx['anchors']==m.v25.simple_context(other,[0,1,2,3])['anchors']
    assert len(ctx['anchors'])==12 and len(ctx['eval_idx'])==18
    assert set(ctx['anchors']).isdisjoint(ctx['eval_idx'])

def test_v35_abstention_and_zero_variance_nonzero_corrections():
    v35=audit.module('run_v35_selective_support_residual_jun')
    base=np.zeros(5)
    members=np.array([[0.,2.,-2.,1.,7.],[0.,2.,-2.,-1.,8.],[0.,2.,-2.,1.,9.]])
    pred,eligible,_,_=v35.selective_prediction(base,members,[0,1,2,3])
    np.testing.assert_array_equal(eligible,[False,True,True,False])
    np.testing.assert_array_equal(pred,[0.,1.,-1.,0.,0.])

def test_bootstrap_checks_partner_geometry():
    with pytest.raises(ValueError):audit.paired_bootstrap(np.zeros(51))
    b=audit.paired_bootstrap(np.ones(52)*.5)
    assert b['ci95']==[.5,.5] and b['mean']==.5

def source_bootstrap_function():
    import ast,types
    tree=ast.parse((P.parent/'v37_bootstrap_source.py').read_text())
    node=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=='bootstrap_nan')
    env={'np':np,'m':types.SimpleNamespace(BOOT=100,SEED=20261010)}
    exec(compile(ast.Module(body=[node],type_ignores=[]),'pinned_v22_bootstrap','exec'),env)
    return env['bootstrap_nan']

def test_v37_bootstrap_fixes_partners_and_resamples_sites():
    fn=source_bootstrap_function()
    arr=np.full((8,58),np.nan)
    for i in range(8):arr[i,:52]=i
    reported=fn(arr,repeats=100)
    assert reported['ci95']==[3.5,3.5]
    draws=np.random.default_rng(20261010).integers(0,8,size=(20000,8))
    ci=np.quantile(np.arange(8)[draws].mean(axis=1),[.025,.975])
    assert ci[0]<3.5<ci[1]

def test_v37_bootstrap_requires_52_sites_per_fixed_partner():
    with pytest.raises(ValueError):source_bootstrap_function()(np.zeros((8,58)),repeats=100)
