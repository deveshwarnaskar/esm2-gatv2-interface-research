"""Oriented graph geometry invariance, discrimination and validation."""
import math
import torch
from interface_esm.graph import build_interface_graph
from interface_esm.oriented_graph import build_oriented_interface_graph

def fixture():
    torch.manual_seed(71)
    ca_t=torch.stack([torch.tensor([float(i)*3,0.,0.]) for i in range(4)])
    ca_b=torch.stack([torch.tensor([float(i)*3,4.,0.]) for i in range(4)])
    nvec=torch.tensor([-1.,.7,0.])
    cvec=torch.tensor([1.2,.4,.5])
    t=torch.stack((ca_t+nvec,ca_t,ca_t+cvec),1)
    b=torch.stack((ca_b+nvec,ca_b,ca_b+cvec),1)
    return t,b

def test_orientation_feature_dimensions_and_contacts():
    t,b=fixture()
    g=build_oriented_interface_graph(t,b)
    assert g.edge_features.shape[1]==31
    assert g.edge_index.shape[1]>1
    assert torch.isfinite(g.edge_features).all()

def test_joint_rotation_translation_invariance():
    t,b=fixture()
    g=build_oriented_interface_graph(t,b)
    phi=.62
    R=torch.tensor([[math.cos(phi),-math.sin(phi),0.],
                    [math.sin(phi),math.cos(phi),0.],
                    [0.,0.,1.]])
    shift=torch.tensor([15.,-3.,7.])
    gp=build_oriented_interface_graph(t@R.T+shift,b@R.T+shift)
    assert torch.equal(g.edge_index,gp.edge_index)
    assert torch.allclose(g.edge_features,gp.edge_features,atol=1e-5)

def test_changes_to_local_frame_detected_with_fixed_calphas():
    t,b=fixture()
    original=build_oriented_interface_graph(t,b)
    pure=build_interface_graph(t[:,1],b[:,1])
    shifted=b.clone()
    shifted[:,0,:]+=torch.tensor([0.,0.,1.])
    new=build_oriented_interface_graph(t,shifted)
    pure_new=build_interface_graph(t[:,1],shifted[:,1])
    assert torch.equal(original.edge_index,new.edge_index)
    assert torch.equal(pure.edge_features,pure_new.edge_features)
    assert (original.edge_features-new.edge_features).abs().max()>0.05

def test_empty_edge_geometry_preserves_feature_width():
    t,b=fixture(); b=b+torch.tensor([0.,100.,0.])
    g=build_oriented_interface_graph(t,b)
    assert g.edge_features.shape==(0,31)
    assert g.edge_index.shape==(2,0)

def test_invalid_frames_or_nonfinite_fail():
    t,b=fixture(); t[:,2]=t[:,1]
    try:build_oriented_interface_graph(t,b)
    except ValueError:pass
    else:raise AssertionError("degenerate frames accepted")

if __name__=="__main__":
    for name,f in list(globals().items()):
        if name.startswith("test_") and callable(f):
            f();print("PASS",name)
    print("ORIENTED GRAPH TESTS PASSED")
