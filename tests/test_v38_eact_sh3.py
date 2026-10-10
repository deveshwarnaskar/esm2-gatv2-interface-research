from __future__ import annotations
import importlib.util
from pathlib import Path
import numpy as np
P=Path(__file__).resolve().parents[1]/'scripts/experiments/run_v38_eact_sh3.py'
s=importlib.util.spec_from_file_location('v38',P); v38=importlib.util.module_from_spec(s); assert s.loader is not None; s.loader.exec_module(v38)

def test_chunk_sequence_limits_and_accounting():
    x='A'*1901; c=v38.chunk_sequence(x); assert [len(z) for z in c]==[900,900,101]; assert ''.join(c)==x

def test_cosine_distance_matrix_geometry():
    E=np.asarray([[1.,0.],[0.,1.],[1.,1.]])
    D=v38.cosine_distance_matrix(E); assert D.shape==(3,3); assert np.allclose(D,D.T); assert np.allclose(np.diag(D),0); assert np.all(D>=0)

def test_beta_zero_predictor_remains_exact_v26_softmax():
    y=np.asarray([[0.,1.,2.],[1.,2.,3.],[2.,1.,4.],[1.5,1.5,3.5]])
    src=np.array([0,1,2]); ctx={'src':src,'cal_flat':np.array([0,1]),'mu':y[src].mean(0)}; D=np.zeros((4,4))
    got=v38.v37.predict_sact((10.,0.),y,y[3],ctx,D,3); exp=v38.v26.predict_simple(('SOFTMAX',10.),y,y[3],ctx)
    assert np.allclose(got,exp,atol=1e-12,rtol=0)

def test_frozen_model_hash_constant_is_sha256():
    assert len(v38.MODEL_SHA)==64; int(v38.MODEL_SHA,16)
