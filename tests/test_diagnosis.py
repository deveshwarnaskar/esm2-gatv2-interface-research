"""PURPOSE: Check diagnostic subarchitectures without scientific claims.
BIOLOGICAL MEANING: Masked native identities cannot enter binder-context messages.
INPUT: Synthetic chains and miniature random ESM-2. OUTPUT: software assertions.
SHAPES: backbone [L,3,3], hidden [L,D], features [E,16/33], logits [1,L+2,V].
MATH: zero-gated cross+intra residual is identity; rigid-frame features are invariant.
PREREQUISITES: Pytest, graph degree, missing atoms, pre-update parallel residuals.
SOURCES: https://github.com/facebookresearch/esm ; https://arxiv.org/abs/2105.14491
"""
from dataclasses import replace
import pytest
import torch
from esm.model.esm2 import ESM2
from interface_esm.data.alignment import AlignedChain
from interface_esm.data.pinder import PinderPair
from interface_esm.diagnostic_model import diagnostic_graph,graphs_for_pair,DiagnosticAdapter
from interface_esm.model import InterfaceESM
from interface_esm.training.diagnostic import DiagnosisConfig,DiagnosticDataset
from interface_esm.data.dataset import pair_to_record,write_manifest
from interface_esm.data.cohort import linked_components,sequence_components


def pair():
    torch.manual_seed(81);torch.set_num_threads(1)
    xyz=torch.randn(10,3,3)
    c=AlignedChain('ACDEFGHIKL',tuple((i,'') for i in range(10)),xyz,torch.ones(10,3,dtype=torch.bool))
    return PinderPair('x','xxxx','train','c',c,replace(c,sequence='MNPQRSTVWY',backbone=xyz+3),('a','b'))


@pytest.mark.parametrize('geometry',['ca','frames'])
def test_graph_connectivity_and_invariance(geometry):
    p=pair();g=graphs_for_pair(p,'knn8',geometry)
    assert int(torch.bincount(g.cross.edge_index[1]).max())<=8
    assert not (g.intra.edge_index[0]==g.intra.edge_index[1]).any()
    q,_=torch.linalg.qr(torch.randn(3,3))
    if torch.linalg.det(q)<0:q[:,0]*=-1
    changed=replace(p,target=replace(p.target,backbone=p.target.backbone@q+4),
                       binder=replace(p.binder,backbone=p.binder.backbone@q+4))
    other=graphs_for_pair(changed,'knn8',geometry)
    for name in ('cross','intra'):
        a,b=getattr(g,name),getattr(other,name)
        torch.testing.assert_close(a.edge_index,b.edge_index)
        torch.testing.assert_close(a.edge_features,b.edge_features,atol=1e-5,rtol=1e-5)
    missing=p.target.atom_mask.clone();missing[0,1]=False
    graph=diagnostic_graph(replace(p.target,atom_mask=missing),p.binder,'12',geometry)
    assert not (graph.edge_index[0]==0).any()
    far=replace(p.binder,backbone=p.binder.backbone+100)
    assert diagnostic_graph(p.target,far,'knn8',geometry).edge_index.shape[1]==0


@pytest.mark.parametrize('scope',['cross','intra','both'])
def test_subarchitecture_zero_gate_gradients_and_no_target_effect_for_intra(scope):
    p=pair();g=graphs_for_pair(p,'10','frames')
    b=ESM2(num_layers=3,embed_dim=32,attention_heads=4).eval()
    a=DiagnosticAdapter(32,scope,'frames');m=InterfaceESM(b,a,1)
    convert=b.alphabet.get_batch_converter()
    bt=convert([('b',p.binder.sequence)])[2];bt[0,2]=b.alphabet.mask_idx
    tt=convert([('t',p.target.sequence)])[2]
    base=b(bt)['logits'].detach();logits=m(bt,tt,g)
    torch.testing.assert_close(logits,base,atol=0,rtol=0)
    logits[0,2,5].backward()
    assert all(x.gate.grad is not None and torch.isfinite(x.gate.grad) for x in a.branches.values())
    assert all(x.grad is None for x in b.parameters())
    with torch.no_grad():
        for branch in a.branches.values():branch.gate.fill_(.4)
        assert not torch.allclose(m(bt,tt,g),base)
        if scope=='intra':
            other=tt.clone();other[0,1]=b.alphabet.get_idx('Y')
            torch.testing.assert_close(m(bt,tt,g),m(bt,other,g),atol=0,rtol=0)


def test_masks_fixed_across_connectivity(tmp_path):
    p=pair();records=[]
    for i,split in enumerate(('train','val','test')):
        # No repeated sequences across splits: one split suffices for this mask test.
        if i:break
        records.append(pair_to_record(p,('ta','bi'),{}))
    path=tmp_path/'manifest.json';write_manifest(records,path,metadata={})
    alphabet=ESM2(num_layers=3,embed_dim=32,attention_heads=4).alphabet
    masks=[]
    for c in ('8','10','12','knn8'):
        data=DiagnosticDataset(path,'train',alphabet,DiagnosisConfig(connectivity=c))
        masks.append(data[0].example.mask)
    assert all(torch.equal(masks[0],m) for m in masks)


def test_components_link_partner_roles():
    p=pair();other=replace(p,example_id='y',pdb_id='yyyy',source_hashes=('c','d'))
    rows=[dict(pdb_id='xxxx',cluster_id='c',cluster_id_R='a',cluster_id_L='b'),
          dict(pdb_id='yyyy',cluster_id='d',cluster_id_R='b',cluster_id_L='z')]
    groups=sequence_components([p.target.sequence,p.binder.sequence])
    c=linked_components([p,other],rows,groups);assert c[0]==c[1]
