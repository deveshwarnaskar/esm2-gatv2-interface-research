"""Render locked exploratory 18-family scores with complete arm and mask checks."""
import argparse
import hashlib
import json
import math
from pathlib import Path

EXPECTED='1a1e1007dd03d52e9a2ccfcf9ad79dbed98fa15c05aed9f20452485fcefb896c'
ARMS={'intra','intra_wide','sequence_wide','pose_wide','joint',
      'intra_source_cycle_175','intra_wide_acute_cycle'}

def analyze(path):
    raw=Path(path).read_bytes();d=json.loads(raw)
    assert d['independent_manifest_sha256']==EXPECTED
    assert d['new_family_count']==18 and d['original_holdout_evaluated'] is False
    assert set(d['arms'])==ARMS
    base=d['baseline']['rows'];ref={r['example_id']:r for r in base}
    assert len(ref)==len(base)==18 and len({r['family'] for r in base})==18
    def verify(rows):
        assert len(rows)==18 and {r['example_id'] for r in rows}==ref.keys()
        for r in rows:
            b=ref[r['example_id']]
            assert (r['family'],r['positions'],r['n_masked'])==(b['family'],b['positions'],b['n_masked'])
            assert r['n_masked']>0 and math.isfinite(r['nll']) and 0<=r['top1']<=1
    verify(base)
    for arm,runs in d['arms'].items():
        assert len(runs)==3,arm
        for run in runs:
            verify(run['rows'])
            assert abs(run['family_macro']['nll']-sum(r['nll'] for r in run['rows'])/18)<1e-6
    assert all(v['n_families']==18 for v in d['paired_comparisons'].values())
    b=d['baseline']['family_macro']['nll']
    lines=['# Fixed exploratory scores on 18 domain-aware families','',
           f"Raw JSON SHA256: `{hashlib.sha256(raw).hexdigest()}`.",
           f"Manifest payload SHA256: `{EXPECTED}`.",
           f"All 18 distinct families and {sum(r['n_masked'] for r in base)} identical masked residues are present in every arm and seed.",
           'Lower family macro NLL is better. Three training seeds are averaged before paired family bootstrap; the 95% intervals resample families.',
           '', '| Frozen model or arm | Family macro NLL | Δ vs frozen ESM-2 | 95% family interval |',
           '|---|---:|---:|---:|',f'| Frozen ESM-2 8M | {b:.6f} | 0 | — |']
    for arm,summary in d['seed_averaged'].items():
        a=summary['paired_vs_base']
        lines.append(f"| {arm} | {summary['metrics']['family_macro']['nll']:.6f} | {a['delta_nll']:+.6f} | [{a['ci95'][0]:+.6f}, {a['ci95'][1]:+.6f}] |")
    lines+=['','## Paired arm contrasts','','| Left minus right; negative favors left | Δ NLL | 95% family interval |','|---|---:|---:|']
    for name,a in d['paired_comparisons'].items():
        lines.append(f"| {name} | {a['delta_nll']:+.6f} | [{a['ci95'][0]:+.6f}, {a['ci95'][1]:+.6f}] |")
    lines+=['','## Interpretation boundary','',
            'This exploratory sample fell short of the prespecified 24-family curation target and has low power for small effects. It scores masked native-residue reconstruction, not physical wrong-pose discrimination, affinity or binder success. Public PDB structures may overlap unknown pretraining sources. The source-cycle arm is nonphysical. No model was selected on these 18 records. The original validation and final holdout were untouched.','']
    return '\n'.join(lines)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('input');p.add_argument('output')
    a=p.parse_args();Path(a.output).write_text(analyze(a.input))
