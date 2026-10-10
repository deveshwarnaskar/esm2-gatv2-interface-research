from __future__ import annotations
import importlib.util
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
P=ROOT/'scripts'/'experiments'/'run_final_rockefeller_v49.py'
spec=importlib.util.spec_from_file_location('final_rock',P); m=importlib.util.module_from_spec(spec); spec.loader.exec_module(m)


def test_frozen_constants():
    assert m.SUPPORT==19 and m.BOOT==20000 and m.MANTEL_PERMUTATIONS==5000
    assert m.SEED==20261011 and m.TARGET=='C144' and len(m.SOURCES)==6
    assert len(m.SIMPLE)==15 and len(m.SACT)==28


def test_sequence_distance_literal_x_and_symmetry():
    assert m.ndist('AAAA','AAAA')==0
    assert m.ndist('AXAA','AAAA')==0.25
    seq={n:'AAAA' for n in m.SOURCES}; seq[m.SOURCES[1]]='AAAT'
    D=m.seq_matrix(m.SOURCES,seq)
    assert D.shape==(6,6) and np.allclose(D,D.T) and np.allclose(np.diag(D),0)


def test_support_is_source_variance_only_with_lexical_ties():
    ids=[f'A{i:03d}V' for i in range(30)]
    Y=np.zeros((6,30)); Y[:,5]=np.arange(6); Y[:,7]=np.arange(6)*2
    order=m.support_order(Y,ids)
    assert order[0]==7 and order[1]==5
    assert len(m.context(Y,ids)['support'])==19


def test_mantel_is_deterministic():
    rng=np.random.default_rng(3); Y=rng.normal(size=(6,40)); D=np.abs(np.subtract.outer(np.arange(6),np.arange(6))).astype(float)/5
    a=m.mantel(D,Y,123); b=m.mantel(D,Y,123)
    assert a==b and a['permutations']==5000


def test_predictors_return_full_landscape_and_acst_ties_are_ordered():
    rng=np.random.default_rng(4); Y=rng.normal(size=(6,80)); ids=[f'M{i:03d}' for i in range(80)]; ctx=m.context(Y,ids); target=rng.normal(size=80)
    for c in (m.SIMPLE[0],m.SIMPLE[-1]):
        p=m.pred_simple(c,Y,target,ctx); assert p.shape==(80,) and np.isfinite(p).all()
    p=m.pred_sact((1.0,2.0),Y,target,ctx,np.linspace(0,1,6)); assert p.shape==(80,) and np.isfinite(p).all()


def test_primary_metric_and_position_block_bootstrap_are_finite():
    rng=np.random.default_rng(5); obs=rng.normal(size=120); ra=obs+rng.normal(scale=.2,size=120); base=obs+rng.normal(scale=.4,size=120); sites=np.repeat(np.arange(30),4)
    mm=m.metrics(obs,ra); assert mm['spearman']>0 and np.isfinite(mm['centered_rmse'])
    old=m.BOOT; m.BOOT=200
    try: b=m.block_boot(obs,ra,base,sites)
    finally: m.BOOT=old
    assert len(b['ra_spearman_ci95'])==2 and b['unit']=='RBD_position'


if __name__=='__main__':
    for name,obj in sorted(globals().items()):
        if name.startswith('test_') and callable(obj): obj(); print(name,'PASS')
