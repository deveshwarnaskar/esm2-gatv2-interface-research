#!/usr/bin/env python3
"""Anonymous array audit; no domain models, data or predictions."""
import argparse
import json
from pathlib import Path
import numpy as np


def pair_pool(u):
    m = len(u)
    return np.mean([u[j,j]+u[k,k]-u[j,k]-u[k,j]
                    for j in range(m) for k in range(j+1,m)], axis=0)


def centered_pool(u):
    c = u-u.mean(axis=0,keepdims=True)-u.mean(axis=1,keepdims=True)+u.mean(axis=(0,1),keepdims=True)
    return np.einsum('iih->h',c)/len(u)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    errors = dict(identity=0., joint_relabeling=0., additive_cancellation=0., antisymmetric_invisibility=0.)
    cases = 0
    for seed in range(5):
        rng = np.random.default_rng(seed)
        for m in range(2,11):
            for h in (1,3,11):
                u = rng.normal(size=(m,m,h))
                lhs = pair_pool(u)
                rhs = 2*m/(m-1)*centered_pool(u)
                p = rng.permutation(m)
                additive = rng.normal(size=(m,1,h))+rng.normal(size=(1,m,h))
                a = rng.normal(size=(m,m,h)); a = a-a.swapaxes(0,1)
                errors['identity'] = max(errors['identity'],float(np.max(np.abs(lhs-rhs))))
                errors['joint_relabeling'] = max(errors['joint_relabeling'],float(np.max(np.abs(lhs-pair_pool(u[p][:,p])))))
                errors['additive_cancellation'] = max(errors['additive_cancellation'],float(np.max(np.abs(pair_pool(additive)))))
                errors['antisymmetric_invisibility'] = max(errors['antisymmetric_invisibility'],float(np.max(np.abs(lhs-pair_pool(u+a)))))
                cases += 1
    witness = np.array([[1.,0.,-1.],[0.,-1.,1.],[-1.,1.,0.]])[:,:,None]
    contrasts = [float(witness[j,j,0]+witness[k,k,0]-witness[j,k,0]-witness[k,j,0]) for j in range(3) for k in range(j+1,3)]
    out = dict(schema_version=1, anonymous_cases=cases, max_errors=errors,
               all_checks_pass=all(e<1e-12 for e in errors.values()),
               pair_information_loss_witness=dict(pair_contrasts=contrasts,pooled=float(pair_pool(witness)[0]),nonzero_centered_tensor=True),
               per_channel_centered_readout_rank=1,
               centered_kernel_dimension='(M-1)^2 - 1, M>=2',
               scope='same arbitrary pair tensor; no equivalence of complete networks or training asserted',
               domain_fitting=False, historical_novelty_established=False)
    assert out['all_checks_pass'] and contrasts == [0.,3.,-3.] and out['pair_information_loss_witness']['pooled']==0.
    Path(args.output).parent.mkdir(parents=True,exist_ok=True)
    Path(args.output).write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print(json.dumps(out,sort_keys=True))


if __name__=='__main__':
    main()
