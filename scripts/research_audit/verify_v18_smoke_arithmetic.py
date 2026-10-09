#!/usr/bin/env python3
"""Reconstruct saved aggregates; never fit or score a model."""
import argparse
from collections import defaultdict
import hashlib
import json
import math
from pathlib import Path

SHA256 = 'd9633480bf2cadf1827c6873dcde31234cc5ca14797ec246a7fa0f295de21a6c'
GIT_BLOB = '23e02b3de8b19fa8820e68659583b8e79ef90325'


def close(a,b):
    assert math.isclose(a,b,rel_tol=0,abs_tol=1e-12),(a,b)


def verify_eval(e):
    rows=e['rows']; groups=defaultdict(list)
    assert len(rows)==58 and len({r['example_id'] for r in rows})==58
    for r in rows:
        assert r['n_masked']==len(r['positions']) and r['n_masked']>0
        groups[r['family']].append(r)
    assert len(groups)==49
    n=sum(r['n_masked'] for r in rows)
    assert e['n_examples']==58 and e['n_families']==49 and e['n_masked']==n
    macro={}
    for metric in ['nll','top1','top5']:
        family={f:sum(r[metric] for r in group)/len(group) for f,group in sorted(groups.items())}
        for f,value in family.items(): close(value,e['per_family'][f][metric])
        macro[metric]=sum(family.values())/len(family)
        close(macro[metric],e['family_macro'][metric])
        close(sum(r[metric]*r['n_masked'] for r in rows)/n,e['residue_micro'][metric])
    close(math.exp(macro['nll']),e['family_macro']['perplexity'])
    return macro


def verify_pair(a,b,saved):
    left={r['example_id']:r for r in a['rows']}; right={r['example_id']:r for r in b['rows']}
    assert left.keys()==right.keys()
    family=defaultdict(list)
    for key in sorted(left):
        x,y=left[key],right[key]
        assert x['family']==y['family'] and x['positions']==y['positions']
        family[x['family']].append(x['nll']-y['nll'])
    values={f:sum(v)/len(v) for f,v in family.items()}
    for f,v in values.items(): close(v,saved['per_family'][f])
    delta=sum(values.values())/len(values)
    close(delta,saved['delta_nll']); close(-delta,saved['geometry_utility'])
    close(sum(v>0 for v in values.values())/len(values),saved['fraction_families_harmed'])
    assert saved['n_families']==49
    return delta


def main():
    p=argparse.ArgumentParser();p.add_argument('--source',required=True);p.add_argument('--output',required=True)
    args=p.parse_args(); raw=Path(args.source).read_bytes()
    if hashlib.sha256(raw).hexdigest()!=SHA256: raise ValueError('Source SHA256 mismatch')
    if hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()!=GIT_BLOB: raise ValueError('Git blob mismatch')
    j=json.loads(raw); base=verify_eval(j['base_validation']); macros={}; utilities={}
    for name,a in j['arms'].items():
        macros[name]=verify_eval(a['actual']);verify_eval(a['rolled_registration'])
        utilities[name]=-verify_pair(a['actual'],a['rolled_registration'],a['actual_vs_rolled_registration'])
        verify_pair(a['actual'],j['base_validation'],a['paired_vs_frozen_esm'])
        close(utilities[name],a['registration_utility']); assert a['trainable_parameters']==108610
    gap=macros['v18']['nll']-macros['linear_control']['nll'];gain=utilities['v18']-utilities['linear_control']
    m=j['decision_metrics']; close(gap,m['v18_minus_linear_actual_family_nll']);close(gain,m['v18_minus_linear_registration_utility'])
    close(utilities['v18'],m['v18_registration_utility']);close(utilities['linear_control'],m['linear_registration_utility'])
    conditions={'nll_gap_le_0p02':gap<=0.02,'v18_registration_utility_positive':utilities['v18']>0,
                'utility_gain_ge_0p0005':gain>=0.0005}
    assert conditions==j['conditions'] and not j['escalate'] and not all(conditions.values())
    assert j['decision']=='DO_NOT_ESCALATE_UNDER_FROZEN_RULE' and gain<0.005
    assert j['config']['seed']==18 and j['config']['epochs']==1
    assert not j['independent_validation'] and not j['original_validation_or_final_holdout_scored']
    report={'schema_version':1,'all_assertions_pass':True,'source_sha256':SHA256,'source_git_blob':GIT_BLOB,
            'evaluations_reconstructed':5,'examples_each':58,'families_each':49,
            'base_actual':base,'actual':macros,'utility':utilities,'actual_nll_gap':gap,'utility_gain':gain,
            'v18_actual_nll_minus_base':macros['v18']['nll']-base['nll'],
            'fails_both_documented_thresholds':True,'required_gain_to_observed_ratio':0.0005/gain,
            'decision':j['decision'],'qualification':'Saved aggregate arithmetic verified. Bootstrap RNG, training execution, source split membership, and physical benefit not independently reproduced.'}
    out=Path(args.output);out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps(report,sort_keys=True))


if __name__=='__main__':main()
