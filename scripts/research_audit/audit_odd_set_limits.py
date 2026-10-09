#!/usr/bin/env python3
"""Independent finite-array audit; no domain data, model weights or fitting."""
import argparse
import json
from pathlib import Path
import numpy as np


def contrasts(u):
    m = len(u)
    return np.array([u[j,j]+u[k,k]-u[j,k]-u[k,j]
                     for j in range(m) for k in range(j+1,m)])


def pool(u, w):
    return np.tanh(contrasts(u) @ w).mean(0)


def silu(x):
    return x / (1 + np.exp(-x))


def bisect(f, a, b):
    fa = f(a)
    assert fa * f(b) <= 0
    for _ in range(80):
        mid = (a+b)/2
        fm = f(mid)
        if fa * fm <= 0:
            b = mid
        else:
            a, fa = mid, fm
    return (a+b)/2


def reachable_witness():
    # Each array has exactly the production-form scalar channel SiLU(q+x_j+y_k).
    # A root search compares formula outputs; it does not train a model.
    rng = np.random.default_rng(18009)
    for attempt in range(50):
        x, y = rng.normal(size=3)*2, rng.normal(size=3)*2
        def u(q):
            return silu(q+x[:,None]+y[None,:])[...,None]
        def summary(q):
            return float(contrasts(u(q)).mean())
        grid = np.linspace(-12,12,241)
        vals = np.array([summary(q) for q in grid])
        target = vals[np.argmax(np.abs(vals))] / 2
        roots = []
        for a,b in zip(grid[:-1],grid[1:]):
            if (summary(a)-target)*(summary(b)-target) < 0:
                roots.append(bisect(lambda q: summary(q)-target,a,b))
        if len(roots) >= 2:
            ua, ub = u(roots[0]), u(roots[-1])
            w = np.array([[0.7,1.4,2.1]])
            gap = float(np.linalg.norm(pool(ua,w)-pool(ub,w)))
            if gap > 1e-5:
                return {'x':x.tolist(),'y':y.tolist(),'queries':[roots[0],roots[-1]],
                        'same_linear_summary_error':abs(summary(roots[0])-summary(roots[-1])),
                        'nonlinear_output_gap':gap,'formula':'SiLU(q+x_j+y_k)'}
    raise AssertionError('No reachable-form witness found')


def run():
    errors = {k:0. for k in ['additive','relabel','two_row_sign','transpose','skew','linear_identity']}
    cases = 0
    ranks = []
    for seed in [18,19,20,21,22]:
        rng = np.random.default_rng(seed)
        for m in range(2,11):
            for h in [1,3,7]:
                u = rng.normal(size=(m,m,h)); w = rng.normal(size=(h,4))
                f, g = rng.normal(size=(m,h)),rng.normal(size=(m,h))
                p = rng.permutation(m)
                skew = rng.normal(size=u.shape); skew -= skew.swapaxes(0,1)
                vals = {
                    'additive':np.max(np.abs(pool(u+f[:,None,:]+g[None,:,:],w)-pool(u,w))),
                    'relabel':np.max(np.abs(pool(u[p][:,p],w)-pool(u,w))),
                    'two_row_sign':np.max(np.abs(pool(u[:2,:2],w)+pool(u[[1,0],:2],w))),
                    'transpose':np.max(np.abs(pool(u.swapaxes(0,1),w)-pool(u,w))),
                    'skew':np.max(np.abs(pool(u+skew,w)-pool(u,w))),
                    'linear_identity':np.max(np.abs(contrasts(u).mean(0)-2*m/(m-1)*(np.einsum('iih->h',u)/m-u.mean((0,1))))),
                }
                for k,v in vals.items(): errors[k] = max(errors[k],float(v))
                cases += 1
    for m in range(2,11):
        basis = np.eye(m*m).reshape(m*m,m,m,1)
        mat = np.stack([contrasts(u)[:,0] for u in basis],axis=1)
        rank = int(np.linalg.matrix_rank(mat)); expected = m*(m-1)//2
        assert rank == expected
        ranks.append({'m':m,'rank':rank,'kernel_dimension':m*m-rank})
    assert max(errors.values()) < 1e-11

    # An explicitly nonadditive array with token set {v,-v,0} is invisible
    # to every bias-free odd encoder, regardless of width or learned weights.
    u = np.zeros((3,3,2)); v = np.array([2.,-1.])
    u[0,1] = -v; u[0,2] = v
    w = np.array([[1.,2.,-3.],[2.,-1.,0.5]])
    d = contrasts(u); out = pool(u,w)
    assert np.linalg.norm(d) > 1 and np.linalg.norm(out) < 1e-12
    # A three-cycle changes assignment score while all transposition contrasts vanish.
    a = np.array([[0.,1.,-1.],[-1.,0.,1.],[1.,-1.,0.]])[...,None]
    assert np.array_equal(contrasts(a),np.zeros((3,1)))
    cycles = [float(a[0,1,0]+a[1,2,0]+a[2,0,0]),float(a[0,2,0]+a[1,0,0]+a[2,1,0])]
    # Mean pooling cannot recover token multiplicity from replicated multisets.
    tokens = np.array([[1.,2.],[-0.2,0.3]])
    rep_error = float(np.max(np.abs(np.tanh(tokens@w).mean(0)-np.tanh(np.repeat(tokens,3,axis=0)@w).mean(0))))
    assert rep_error < 1e-12
    reachable = reachable_witness()
    assert reachable['same_linear_summary_error'] < 1e-12
    control_actual, control_roll, candidate_actual, candidate_roll = 1.,1.1,1.01,1.116
    gate_witness = {'control_actual_nll':control_actual,'control_roll_nll':control_roll,
                    'candidate_actual_nll':candidate_actual,'candidate_roll_nll':candidate_roll,
                    'actual_nll_gap':candidate_actual-control_actual,
                    'utility_gain':(candidate_roll-candidate_actual)-(control_roll-control_actual)}
    gate_witness['passes_0p005_rule'] = bool(gate_witness['actual_nll_gap'] <= 0.02
        and candidate_roll-candidate_actual > 0 and gate_witness['utility_gain'] >= 0.005)
    assert gate_witness['passes_0p005_rule'] and candidate_actual > control_actual
    return {'schema_version':1,'anonymous_only':True,'all_assertions_pass':True,
            'array_cases':cases,'max_errors':errors,'rank_checks':ranks,
            'centrally_symmetric_token_witness':{'tokens':d.tolist(),'output':out.tolist()},
            'cycle_witness':{'pair_contrasts':contrasts(a).tolist(),'cycle_scores':cycles},
            'replicated_multiset_error':rep_error,'production_form_anti_collapse_witness':reachable,
            'utility_gate_can_pass_with_worse_actual_nll':gate_witness,
            'qualification':'Arbitrary-array blind spots do not certify realizability by the production pair encoder or failure of its intact base path.',
            'novelty':'UNPROVED','empirical_benefit':'NOT_TESTED'}


if __name__ == '__main__':
    p = argparse.ArgumentParser(); p.add_argument('--output',required=True); args=p.parse_args()
    report=run(); value=json.dumps(report,indent=2,sort_keys=True)+'\n'
    out=Path(args.output); out.parent.mkdir(parents=True,exist_ok=True); out.write_text(value)
    print(json.dumps({'pass':True,'cases':report['array_cases'],'ranks':len(report['rank_checks']),
                      'max_error':max(report['max_errors'].values()),
                      'reachable_witness':report['production_form_anti_collapse_witness']},sort_keys=True))
