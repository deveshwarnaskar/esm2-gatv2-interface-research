#!/usr/bin/env python3
"""Anonymous categorical audit; no domain inputs, fitting or generation."""
import argparse
import json
from pathlib import Path
import numpy as np


def logsoftmax(x,axis=-1):
    z=x-np.max(x,axis=axis,keepdims=True)
    return z-np.log(np.exp(z).sum(axis=axis,keepdims=True))


def scores(prior,energy,observed):
    logp=logsoftmax(prior[None,:,:]+energy)
    ll=logp[:,np.arange(len(observed)),observed].sum(1)
    r=ll-prior[np.arange(len(observed)),observed].sum()
    return logp,ll,r


def run():
    max_cancel=max_gradient=max_gauge=0.; cases=0
    for seed in [19,20,21,22,23]:
        rng=np.random.default_rng(seed)
        for k in [2,3,6]:
            for n in [1,3,9]:
                for c in [2,5,20]:
                    prior=logsoftmax(rng.normal(size=(n,c)))
                    e=rng.normal(size=(k,n,c));a=rng.integers(c,size=n)
                    p,ll,r=scores(prior,e,a)
                    max_cancel=max(max_cancel,float(np.max(np.abs(logsoftmax(r)-logsoftmax(ll)))))
                    shifted=e+rng.normal(size=(k,n,1))
                    p2,ll2,r2=scores(prior,shifted,a)
                    max_gauge=max(max_gauge,float(np.max(np.abs(p2-p))))
                    # The target-choice loss's derivative under shared normalized scores.
                    q=np.exp(logsoftmax(r)); t=0;i=0;b=int(a[0]);h=1e-5
                    ep=e.copy();em=e.copy();ep[t,i,b]+=h;em[t,i,b]-=h
                    loss=lambda v:-logsoftmax(scores(prior,v,a)[2])[0]
                    fd=(loss(ep)-loss(em))/(2*h)
                    analytic=(q[t]-1)*(1-np.exp(p[t,i,b]))
                    max_gradient=max(max_gradient,abs(float(fd-analytic)));cases+=1
    assert max_cancel<1e-12 and max_gauge<1e-12 and max_gradient<1e-8
    # Context-dependent category preferences can encode nuisance information.
    # Scalar-shift invariance does not prevent this generic shortcut.
    p=np.array([[.9,.1],[.1,.9]])
    retrieval=np.array([np.exp(logsoftmax(np.log(p[:,a])))[a] for a in [0,1]])
    assert np.allclose(retrieval,.9)
    # Same normalized conditionals used at each coordinate need not define a
    # normalized joint distribution when they depend on each other's observations.
    px1=np.array([.2,.8]);py1=np.array([.4,.6])
    products=[]
    for x in [0,1]:
        for y in [0,1]:
            products.append(float((px1[y] if x else 1-px1[y])*(py1[x] if y else 1-py1[x])))
    ratios=[(px1[1]/(1-px1[1]))/(px1[0]/(1-px1[0])),
            (py1[1]/(1-py1[1]))/(py1[0]/(1-py1[0]))]
    assert not np.isclose(sum(products),1) and not np.isclose(*ratios)
    # A shared reference must be common to all compared contexts.
    different_reference=np.array([0.,3.])
    shared_ll=np.array([-2.,-2.])
    boundary=float(np.max(np.abs(logsoftmax(shared_ll-different_reference)-logsoftmax(shared_ll))))
    assert boundary>1
    return {'schema_version':1,'anonymous_only':True,'all_assertions_pass':True,'cases':cases,
            'ratio_vs_direct_classifier_max_error':max_cancel,'gauge_max_error':max_gauge,
            'classifier_gradient_max_error':max_gradient,
            'nuisance_category_preference_retrieval_probability':retrieval.tolist(),
            'conditional_compatibility_witness':{'joint_product_sum':sum(products),'cross_odds_ratios':ratios,
                'qualification':'Applies to observation-dependent full-conditionals, not fixed-context factorization or coherent autoregression.'},
            'nonshared_reference_boundary_logprob_difference':boundary,
            'novelty':'UNPROVED','empirical_benefit':'UNTESTED'}


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True);args=p.parse_args()
    r=run();out=Path(args.output);out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(r,sort_keys=True,indent=2)+'\n');print(json.dumps(r,sort_keys=True))
