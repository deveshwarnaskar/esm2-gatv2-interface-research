import hashlib,importlib,json,os,subprocess,sys
from pathlib import Path
import numpy as np
import pytest

ROOT=Path(__file__).resolve().parents[1]
PACKAGE=ROOT/'research/sact_portable_20261010'
sys.path.insert(0,str(PACKAGE/'src'))
from sact_transfer import predict,tilt_distribution,AMINO_ACIDS
from sact_transfer.operator import transfer_landscape as portable_transfer

def example():return json.loads((PACKAGE/'examples/input.json').read_text())

def test_verbatim_pinned_operator_and_original_predictions():
    from interface_esm.sequence_anchored_transfer import transfer_landscape
    raw=(PACKAGE/'src/sact_transfer/operator.py').read_bytes()
    assert raw==(ROOT/'src/interface_esm/sequence_anchored_transfer.py').read_bytes()
    assert hashlib.sha256(raw).hexdigest()==json.loads((PACKAGE/'SOURCE_MANIFEST.json').read_text())['operator_sha256']
    x=np.random.default_rng(17).normal(size=(3,40))
    for a,b in zip(portable_transfer(x,[0,4],[.1,.2],[.1,.5,.9],tau=.1,beta=2),transfer_landscape(x,[0,4],[.1,.2],[.1,.5,.9],tau=.1,beta=2)):
        np.testing.assert_array_equal(a,b)

def test_probabilities_preserve_support_and_normalize():
    p=np.zeros((1,20));p[0,0]=.2;p[0,1]=.8
    out=tilt_distribution(p,np.arange(20)[None,:],strength=3)
    assert out[0,0]>0 and out[0,1]>0
    np.testing.assert_array_equal(out[0,2:],np.zeros(18))
    np.testing.assert_allclose(out.sum(axis=1),1,atol=1e-15)

def test_odds_change_matches_effect_difference():
    p=np.full((1,20),.05);p[0,0]=.02;p[0,1]=.08
    scores=np.zeros((1,20));scores[0,0]=.4;scores[0,1]=-.2
    out=tilt_distribution(p,scores,strength=2)
    assert np.log(out[0,0]/out[0,1])-np.log(p[0,0]/p[0,1])==pytest.approx(1.2)

def test_zero_strength_is_exact_prior_and_score_shift_is_invariant():
    p=np.full((2,20),.05);scores=np.arange(40).reshape(2,20)/10
    np.testing.assert_array_equal(tilt_distribution(p,scores,strength=0),p)
    np.testing.assert_allclose(tilt_distribution(p,scores,strength=2),tilt_distribution(p,scores+np.array([[100],[200]]),strength=2),atol=1e-14)

def test_extreme_scores_are_finite_and_normalized():
    p=np.full((1,20),.05);s=np.full((1,20),-1e308);s[0,2]=1e308
    out=tilt_distribution(p,s,strength=1e308)
    assert np.isfinite(out).all();assert out[0,2]==1.;assert out.sum()==1.

@pytest.mark.parametrize('p,s,g',[
    (np.ones((1,19))/19,np.ones((1,19)),1),
    (np.ones((1,20)),np.ones((1,20)),1),
    (np.full((1,20),.05),np.full((1,20),float('nan')),1),
    (np.full((1,20),.05),np.ones((1,20)),-1),
    (np.full((1,20),.05),np.ones((1,20)),float('inf')),
])
def test_invalid_probability_contract_rejected(p,s,g):
    with pytest.raises(ValueError):tilt_distribution(p,s,strength=g)

def test_pipeline_support_only_and_canonical_order():
    p=example();out=predict(p)
    assert len(out['predicted_scores'])==2 and len(out['predicted_scores'][0])==20
    assert out['status']['de_novo_binder_success']=='NOT_ESTABLISHED'
    np.testing.assert_allclose(np.array(out['amino_acid_probabilities']).sum(axis=1),1)
    p['target_query_outcomes']=[1]
    with pytest.raises(ValueError,match='support-only'):predict(p)

@pytest.mark.parametrize('change',[
    {'amino_acid_order':AMINO_ACIDS[::-1]}, {'wild_type_amino_acids':'A'},
    {'score_semantics':''}, {'sibling_landscapes':np.zeros((2,2,19)).tolist()},
])
def test_no_implicit_19_to_20_or_column_relabeling(change):
    p=example();p.update(change)
    with pytest.raises(ValueError):predict(p)

def test_cli_preserves_existing_outputs_and_needs_no_torch(tmp_path):
    env=dict(os.environ,PYTHONPATH=str(PACKAGE/'src'))
    out=tmp_path/'output.json'
    cmd=[sys.executable,'-m','sact_transfer.cli','--input',str(PACKAGE/'examples/input.json'),'--output',str(out)]
    r=subprocess.run(cmd,env=env,text=True,capture_output=True);assert r.returncode==0,r.stderr
    before=out.read_bytes();r=subprocess.run(cmd,env=env,text=True,capture_output=True)
    assert r.returncode!=0 and out.read_bytes()==before
    check=subprocess.run([sys.executable,'-c','import sact_transfer,sys; assert "torch" not in sys.modules; assert "esm" not in sys.modules'],env=env,text=True,capture_output=True)
    assert check.returncode==0,check.stderr
