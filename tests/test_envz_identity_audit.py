import importlib.util
from pathlib import Path
import pytest

p=Path(__file__).resolve().parents[1]/'scripts/experiments/audit_independent_envz_identity.py'
spec=importlib.util.spec_from_file_location('envz_identity',p);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)

def test_named_key_does_not_use_serialization_index():
    ids,meta=m.assay_indices(b',index,mean_on\n0,5,3.5\n1,9,2.5\n')
    assert ids=={5,9};assert meta['unnamed_equals_named'] is False

def test_duplicate_named_keys_rejected():
    with pytest.raises(ValueError,match='Duplicate'):
        m.assay_indices(b'index,mean_on\n5,3.5\n5,2.5\n')

def test_no_named_key_rejected():
    with pytest.raises(ValueError,match='index'):
        m.assay_indices(b',mean_on\n0,3.5\n1,2.5\n')

def test_three_partner_inner_geometry_degenerates():
    assert m.inner_source_count(3)==1
    assert m.inner_source_count(4)==2

@pytest.mark.parametrize('bad',[0,2,3.5,'3'])
def test_invalid_nested_geometry_rejected(bad):
    with pytest.raises(ValueError):m.inner_source_count(bad)

def test_one_sibling_actual_operator_cannot_identify_parameters():
    import numpy as np
    from interface_esm.sequence_anchored_transfer import transfer_landscape
    x=np.array([[0.2,-0.4,0.8]])
    for tau in (0.1,1,10,100):
        for beta in (0,0.5,1,2,4,8,16):
            prediction,weights=transfer_landscape(x,[0],[0.9],[0.73],tau=tau,beta=beta)
            np.testing.assert_array_equal(weights,[1.0])
            np.testing.assert_array_equal(prediction,x[0])

def test_two_siblings_allow_parameter_dependent_predictions():
    import numpy as np
    from interface_esm.sequence_anchored_transfer import transfer_landscape
    x=np.array([[0.,0.,1.],[1.,1.,-1.]])
    a,_=transfer_landscape(x,[0],[0.],[0.,1.],tau=1,beta=0)
    b,_=transfer_landscape(x,[0],[0.],[0.,1.],tau=1,beta=4)
    assert not np.allclose(a,b)
