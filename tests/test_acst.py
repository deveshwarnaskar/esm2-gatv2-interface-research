from __future__ import annotations
import numpy as np
from interface_esm.acst import TransferExpert, calibration_feature_indices, centered_calibration_mse, predict_profile, rank_probe_groups


def test_probe_ranking_prefers_variable_group():
    x=np.array([[0,0,0,0],[0,1,0,0],[0,2,0,0]],float)
    groups=((0,),(1,),(2,3))
    assert rank_probe_groups(x,groups)[0]==1


def test_calibration_group_expansion_is_nested():
    groups=((0,1),(2,),(3,4))
    rank=(2,0,1)
    assert calibration_feature_indices(groups,rank,1).tolist()==[3,4]
    assert calibration_feature_indices(groups,rank,2).tolist()==[3,4,0,1]


def test_softmax_transfer_prefers_matching_sibling_pattern():
    x=np.array([[0,1,3,0],[2,4,7,1],[5,5,9,2]],float)
    idx=np.array([0,1])
    y=np.array([2,4],float)
    p=predict_profile(x,y,idx,TransferExpert("SOFTMAX",100.0))
    assert np.allclose(p,x[1],atol=1e-6)


def test_ridge_transfer_is_finite_and_full_length():
    x=np.array([[0,0,1,1],[1,1,2,2],[2,2,5,5]],float)
    p=predict_profile(x,np.array([1.2,1.2]),[0,1],TransferExpert("FULL_RIDGE",1.0))
    assert p.shape==(4,) and np.isfinite(p).all()


def test_centered_mse_is_shift_invariant():
    x=np.array([[0,1,3],[10,11,8]],float)
    a=centered_calibration_mse(x,np.array([5,6]),[0,1])
    b=centered_calibration_mse(x,np.array([50,51]),[0,1])
    assert np.allclose(a,b)
