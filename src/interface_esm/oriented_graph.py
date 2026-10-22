"""Rotation/translation-invariant oriented local-backbone interface features.

Use N, CA, C atoms to establish a right-handed residue-local frame.
For each contact, encode C-alpha distance RBF, direction in target local
frame, opposite direction in binder local frame, and 3x3 frame alignment.
This provides orientation evidence absent in pure distance-only RBF graphs.

This is a *minimal* backbone directional representation: it is not atomistic
surface geometry, electrostatics, solvent accessibility or residue contacts
based on side-chain conformations. Source residue/structure mapping remains
the caller's responsibility. No learned biological accuracy claimed.
"""
from __future__ import annotations
import math
import torch
from torch import Tensor
from .graph import InterfaceGraph

def _frames(bb: Tensor) -> Tensor:
    # [N,3,3] with atoms in (N, CA, C) order.
    if bb.ndim!=3 or bb.shape[1:]!=(3,3) or bb.shape[0]<1:
        raise ValueError("backbones must be [N,3,3] ordered N/CA/C")
    if not bb.is_floating_point() or not torch.isfinite(bb).all():
        raise ValueError("backbones must be finite floating point")
    n,ca,c=bb[:,0],bb[:,1],bb[:,2]
    x=c-ca
    nx=torch.linalg.vector_norm(x,dim=1,keepdim=True)
    if torch.any(nx<1.e-5):
        raise ValueError("degenerate CA-C axis")
    x=x/nx
    y=n-ca
    y=y-(y*x).sum(-1,keepdim=True)*x
    ny=torch.linalg.vector_norm(y,dim=1,keepdim=True)
    if torch.any(ny<1.e-5):
        raise ValueError("degenerate N-CA-C frame")
    y=y/ny
    z=torch.cross(x,y,dim=-1)
    return torch.stack((x,y,z),dim=-1)

def build_oriented_interface_graph(target_bb: Tensor, binder_bb: Tensor,
                                   cutoff: float=8.0,n_rbf: int=16) -> InterfaceGraph:
    if not math.isfinite(cutoff) or cutoff<=0 or n_rbf<2:
        raise ValueError("cutoff must be finite positive; n_rbf >=2")
    if target_bb.dtype!=binder_bb.dtype or target_bb.device!=binder_bb.device:
        raise ValueError("both chain backbones must share dtype and device")
    ft=_frames(target_bb);fb=_frames(binder_bb)
    ca_t=target_bb[:,1];ca_b=binder_bb[:,1]
    dd=torch.cdist(ca_t,ca_b)
    src,dst=torch.where(dd<=cutoff)
    # For empty graphs, all features preserve a well-defined 31-D width.
    dvec=ca_b[dst]-ca_t[src]
    dn=torch.linalg.vector_norm(dvec,dim=-1)
    dunit=dvec/dn.clamp_min(1.e-5)[:,None]
    ds=dd[src,dst]
    centers=torch.linspace(0,cutoff,n_rbf,device=dd.device,dtype=dd.dtype)
    rbf=torch.exp(-((ds[:,None]-centers)/(cutoff/(n_rbf-1))).square())
    target_direction=torch.einsum("ekj,ek->ej",ft[src],dunit)
    binder_direction=torch.einsum("ekj,ek->ej",fb[dst],-dunit)
    rel=torch.matmul(ft[src].transpose(1,2),fb[dst]).reshape(-1,9)
    features=torch.cat((rbf,target_direction,binder_direction,rel),dim=-1)
    g=InterfaceGraph(torch.stack((src,dst)),features,ca_t.shape[0],ca_b.shape[0])
    g.validate()
    return g
