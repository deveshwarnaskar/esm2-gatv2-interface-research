"""Paired 59-family post-hoc homology sensitivity, filtering by sequence only."""
from collections import defaultdict
import argparse
import hashlib
import json
import random
from pathlib import Path


def percentile(values, q):
    a = sorted(values)
    idx = (len(a)-1)*q
    lo = int(idx)
    return a[lo] + (a[min(lo+1,len(a)-1)]-a[lo])*(idx-lo)


def paired(left, right):
    assert left.keys() == right.keys() and len(left) == 59
    differences = [left[k]-right[k] for k in sorted(left)]
    rng = random.Random(2026)
    means = [sum(differences[rng.randrange(59)] for _ in range(59))/59
             for _ in range(10000)]
    return sum(differences)/59, (percentile(means,.025),percentile(means,.975))


def analyze(score_path, audit_path):
    raw = Path(score_path).read_bytes()
    doc = json.loads(raw)
    audit = json.loads(Path(audit_path).read_bytes())
    assert audit['manifest_sha256'] == doc['independent_manifest_sha256']
    excluded = {h['example_id'] for h in audit['hits']
                if h['identity'] >= .4 and
                min(h['new_length'],h['historical_length'])*h['shorter_coverage'] >= 40}
    assert excluded == {'rcsb_10VB','rcsb_8SE7','rcsb_8VSR','rcsb_9H1N','rcsb_9W3A'}
    base = {r['example_id']:r for r in doc['baseline']['rows'] if r['example_id'] not in excluded}
    assert len(base) == 59 and len({r['family'] for r in base.values()}) == 59
    masks = sum(r['n_masked'] for r in base.values())
    baseline = {k:r['nll'] for k,r in base.items()}
    arms = {}
    for arm, runs in doc['arms'].items():
        assert len(runs) == 3
        maps = [{r['example_id']:r for r in run['rows'] if r['example_id'] not in excluded} for run in runs]
        for m in maps:
            assert m.keys() == base.keys()
            assert all(m[k]['positions'] == base[k]['positions'] for k in base)
        arms[arm] = {k:sum(m[k]['nll'] for m in maps)/3 for k in base}
    lines = ['# Score-blind domain-overlap sensitivity: 59 families','',
             f"Original raw 64-family JSON SHA-256: `{hashlib.sha256(raw).hexdigest()}`.",
             f"Removed five predefined possible homolog families: {', '.join(sorted(excluded))}.",
             f"All arms retain the same {masks} native masked positions across 59 families. Lower NLL is better.",
             'Intervals use 10,000 paired family bootstrap draws after seed averaging (Python RNG seed 2026).',
             '', '| Fixed model | Family macro NLL | Δ vs ESM-2 | 95% family interval |',
             '|---|---:|---:|---:|']
    b = sum(baseline.values())/59
    lines.append(f'| Frozen ESM-2 8M | {b:.6f} | 0 | — |')
    for arm in sorted(arms):
        diff,ci = paired(arms[arm],baseline)
        lines.append(f'| {arm} | {sum(arms[arm].values())/59:.6f} | {diff:+.6f} | [{ci[0]:+.6f}, {ci[1]:+.6f}] |')
    lines += ['', '## Paired arm contrasts','', '| Left minus right | Δ NLL | 95% family interval |', '|---|---:|---:|']
    for name in doc['paired_comparisons']:
        left,right = name.split('_minus_')
        diff,ci = paired(arms[left],arms[right])
        lines.append(f'| {name} | {diff:+.6f} | [{ci[0]:+.6f}, {ci[1]:+.6f}] |')
    lines += ['', 'This filtered analysis is a score-blind sensitivity, not a new registered holdout. Residual remote homology and multiple comparisons remain possible. There is no affinity or physical pose-decoy endpoint.', '']
    return '\n'.join(lines)


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('scores');p.add_argument('audit');p.add_argument('output')
    a = p.parse_args()
    Path(a.output).write_text(analyze(a.scores,a.audit))
