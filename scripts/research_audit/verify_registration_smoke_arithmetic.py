"""Verify aggregate means and the saved frozen gate; never execute a model."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--expected-blob-sha", required=True)
    args = parser.parse_args()
    raw = Path(args.input).read_bytes()
    git_blob = hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()
    if git_blob != args.expected_blob_sha:
        raise ValueError("input does not match the pinned Git blob")
    source = json.loads(raw)
    if source['original_validation_or_final_holdout_scored'] is not False:
        raise ValueError("saved result has an unexpected protected-data flag")
    if source['config']['epochs'] != 1 or source['config']['seed'] != 7:
        raise ValueError("unexpected saved smoke configuration")
    entries = [('base', source['base_validation'])]
    for name, arm in source['arms'].items():
        entries += [(name+'_actual', arm['actual']), (name+'_rolled', arm['rolled_registration'])]
    means, checks = {}, []
    for name, metric in entries:
        values = np.array([f['nll'] for f in metric['per_family'].values()], dtype=float)
        if len(values) != 43 or not np.isfinite(values).all():
            raise ValueError("unexpected family values")
        mean = float(values.mean())
        saved = metric['family_macro']['nll']
        error = abs(mean-saved)
        if error > 1e-12:
            raise ValueError("saved macro arithmetic mismatch")
        means[name] = mean
        checks.append({'metric': name, 'families': len(values), 'mean_error': error})
    delta = means['v12_actual']-means['standard_actual']
    utility = {a: means[a+'_rolled']-means[a+'_actual'] for a in ['standard','v12']}
    utility_delta = utility['v12']-utility['standard']
    decision = delta <= 0.02 and utility_delta >= 0.005
    if abs(delta-source['v12_minus_standard_actual_family_nll']) > 1e-12:
        raise ValueError("saved actual delta mismatch")
    if abs(utility_delta-source['v12_minus_standard_registration_utility']) > 1e-12:
        raise ValueError("saved utility delta mismatch")
    if decision is not source['predeclared_escalation_to_larger_dev_comparison']:
        raise ValueError("saved escalation decision mismatch")
    output = {'schema_version': 1, 'status': 'pinned_smoke_arithmetic_verified',
              'input_git_blob_sha': git_blob, 'input_sha256': hashlib.sha256(raw).hexdigest(),
              'checks': checks, 'v12_minus_standard_nll': delta,
              'registration_utilities': utility, 'utility_delta': utility_delta,
              'thresholds': {'maximum_nll_delta': 0.02, 'minimum_utility_delta': 0.005},
              'escalate': decision, 'new_fit': False, 'new_predictions': False,
              'holdout_access': False,
              'scope': 'saved means and gate only; no training, bootstrap or independent split certification'}
    Path(args.output).write_text(json.dumps(output,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'status':output['status'],'escalate':decision}))


if __name__ == '__main__':
    main()
