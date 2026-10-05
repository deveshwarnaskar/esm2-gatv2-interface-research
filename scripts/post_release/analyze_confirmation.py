"""Audit and render the locked 64-family comparison without fitting models."""
import argparse
import hashlib
import json
import math
from pathlib import Path


def analyze(path):
    p = Path(path)
    raw = p.read_bytes()
    d = json.loads(raw)
    assert d['independent_manifest_sha256'] == '6ea050c2526f925a793e0f11b9262b41ab5c8c2cba6bbfe455c848cb5640fe3b'
    assert d['new_family_count'] == 64 and d['original_holdout_evaluated'] is False
    base = d['baseline']['rows']
    ref = {r['example_id']: r for r in base}
    assert len(ref) == 64 and len({r['family'] for r in base}) == 64
    def verify(rows):
        assert len(rows) == 64 and {r['example_id'] for r in rows} == ref.keys()
        for r in rows:
            b = ref[r['example_id']]
            assert r['family'] == b['family'] and r['positions'] == b['positions']
            assert r['n_masked'] == b['n_masked'] and r['n_masked'] > 0
            assert math.isfinite(r['nll']) and 0 <= r['top1'] <= 1
    verify(base)
    for arm, runs in d['arms'].items():
        assert len(runs) == 3, arm
        for run in runs:
            verify(run['rows'])
            assert abs(run['family_macro']['nll'] - sum(r['nll'] for r in run['rows'])/64) < 1e-6
    assert set(d['arms']) == {'intra', 'intra_wide', 'sequence_wide', 'pose_wide',
                             'joint', 'intra_source_cycle_175', 'intra_wide_acute_cycle'}
    assert all(v['n_families'] == 64 for v in d['paired_comparisons'].values())
    lines = ['# Post-release 64-family independent confirmation', '',
             f"Raw JSON SHA-256: `{hashlib.sha256(raw).hexdigest()}`.",
             f"Manifest payload SHA-256: `{d['independent_manifest_sha256']}`.",
             '', f"All 64 distinct families and {sum(r['n_masked'] for r in base)} fixed masked residues are present at identical positions in every seed and arm.",
             'Family macro NLL is lower when reconstruction improves. Three training seeds are averaged before paired family bootstrap; intervals resample families, not training runs.',
             '', '| Fixed model/ablation | Family macro NLL | Δ NLL vs frozen ESM-2 | 95% family interval |',
             '|---|---:|---:|---:|']
    b = d['baseline']['family_macro']['nll']
    lines.append(f'| Frozen ESM-2 8M | {b:.6f} | 0 | — |')
    for arm, summary in d['seed_averaged'].items():
        a = summary['paired_vs_base']
        lines.append(f"| {arm} | {summary['metrics']['family_macro']['nll']:.6f} | {a['delta_nll']:+.6f} | [{a['ci95'][0]:+.6f}, {a['ci95'][1]:+.6f}] |")
    lines += ['', '## Paired arm contrasts', '', '| Left minus right (negative favors left) | Δ NLL | 95% family interval |', '|---|---:|---:|']
    for name, a in d['paired_comparisons'].items():
        lines.append(f"| {name} | {a['delta_nll']:+.6f} | [{a['ci95'][0]:+.6f}, {a['ci95'][1]:+.6f}] |")
    lines += ['', '## Interpretation boundary', '',
              'This is masked native-residue reconstruction in public post-release PDB complexes. It is not an assay of affinity, design success or physical wrong-pose recognition. The source-cycle control is nonphysical. Training used the reused 228/64 train-derived split; the original validation and final holdout were not evaluated. Multiple exploratory comparisons and family sampling uncertainty limit inference.', '']
    return '\n'.join(lines)


if __name__ == '__main__':
    a = argparse.ArgumentParser()
    a.add_argument('input')
    a.add_argument('output')
    args = a.parse_args()
    Path(args.output).write_text(analyze(args.input))
