"""Paired old-development aggregate for a preregistered graph-identity control."""
import argparse
from collections import defaultdict
import json
from pathlib import Path
import numpy as np

SEEDS=(7,17,27)
def load(root,arm):
    rows=[]
    for seed in SEEDS:
        x=json.load(open(Path(root)/arm/f'seed_{seed}'/'result.json'))
        assert x['manifest_sha']=='1a12e6af4d1fb16ecafbb7d306f8baea51a8bcea1ce1e4eabb0c6c956bf6f0ae'
        assert not x['test_evaluated']
        rows.append(x['validation']['rows'])
    return rows

def average(runs):
    maps=[{r['example_id']:r for r in run} for run in runs]
    assert all(set(m)==set(maps[0]) for m in maps)
    return {k:{'family':r['family'],'positions':r['positions'],
               'nll':sum(m[k]['nll'] for m in maps)/len(maps)}
            for k,r in maps[0].items()}

def compare(a,b):
    assert set(a)==set(b)
    family=defaultdict(list)
    for k,x in a.items():
        y=b[k]
        assert (x['family'],x['positions'])==(y['family'],y['positions'])
        family[x['family']].append(x['nll']-y['nll'])
    values=np.array([np.mean(family[k]) for k in sorted(family)])
    rng=np.random.default_rng(2026)
    boot=values[rng.integers(0,len(values),size=(10000,len(values)))].mean(axis=1)
    return {'delta_nll':float(values.mean()),'ci95':np.quantile(boot,[.025,.975]).tolist(),
            'families':len(values),'fraction_harmed':float((values>0).mean()),
            'per_family':dict(zip(sorted(family),values.tolist()))}

def macro(rows):
    groups=defaultdict(list)
    for row in rows.values():groups[row['family']].append(row['nll'])
    return float(np.mean([np.mean(v) for v in groups.values()]))

def main(args):
    c=average(load(args.control,'intra_source_cycle_175'))
    w=average(load(args.archived,'intra_wide'))
    s=average(load(args.archived,'sequence_wide'))
    report={'schema':1,'dataset':'reused 228/64 old development; not independent',
        'control_family_macro_nll':macro(c),
        'native_intra_wide_family_macro_nll':macro(w),
        'sequence_wide_family_macro_nll':macro(s),
        'native_minus_control':compare(w,c),'native_minus_sequence_wide':compare(w,s),
        'control_minus_sequence_wide':compare(c,s),
        'note':'Family CI resamples after seed averaging; exploratory reused split; no independent outcome.'}
    Path(args.output).write_text(json.dumps(report,sort_keys=True,separators=(',',':'))+'\n')
    print(json.dumps({k:v for k,v in report.items() if k not in {'native_minus_control','native_minus_sequence_wide','control_minus_sequence_wide'}}))
    for k in ('native_minus_control','native_minus_sequence_wide','control_minus_sequence_wide'):
        print(k,report[k]['delta_nll'],report[k]['ci95'])

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--control',required=True)
    p.add_argument('--archived',required=True);p.add_argument('--output',required=True)
    main(p.parse_args())
