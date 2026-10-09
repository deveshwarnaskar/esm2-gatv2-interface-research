"""Aggregate supervision-rank coverage for pinned human PDZ data; no fitting."""
import hashlib
import json
import math
import re
import sys
from collections import Counter
from pathlib import Path
from reconcile_pdz_supervision_counts import EXPECTED, workbook_rows
from audit_pdz_matched_quality import COHORTS, load_sources, reference, prepare

AA20 = set('ACDEFGHIKLMNPQRSTVWY')


def coverage(keys, wt):
    seen = set()
    counts = Counter()
    for key in keys:
        m = re.fullmatch(r'([A-Z])(\d+)([A-Z])', key)
        if not m:
            raise ValueError('Noncanonical mutation key')
        w, pos, a = m[1], int(m[2]), m[3]
        if w not in AA20 or a not in AA20 or not 1 <= pos <= len(wt):
            raise ValueError('Invalid mutation index/alphabet')
        if wt[pos - 1] != w:
            raise ValueError('WT differs from pinned direct sequence')
        if a == w:
            continue
        if key in seen:
            raise ValueError('Duplicate substitution in unique input')
        seen.add(key)
        counts[pos] += 1
    histogram = Counter(counts.get(p, 0) for p in range(1, len(wt) + 1))
    assert all(0 <= n <= 19 for n in counts.values())
    # Two target contexts and WT-star substitution edges: each observed edge
    # gives one independent contrast direction at that position.
    ranks = sum(counts.values())
    return {
        'distinct_nonwt_substitutions': len(seen),
        'position_count': len(wt),
        'positions_with_any_measured_contrast': sum(n > 0 for n in counts.values()),
        'positions_with_all_19_nonwt_transitions': histogram.get(19, 0),
        'nonwt_transition_count_histogram': {str(n): histogram[n] for n in sorted(histogram)},
        'sum_identified_interaction_dimensions': ranks,
        'sum_possible_interaction_dimensions': 19 * len(wt),
        'sum_unidentified_interaction_dimensions': 19 * len(wt) - ranks,
    }


def main():
    raw = Path(sys.argv[1]).read_bytes()
    assert hashlib.sha256(raw).hexdigest() == EXPECTED
    assays = {}
    for row in workbook_rows(raw):
        if not math.isfinite(float(row['ddg'])):
            continue
        key = row['WT_aa'] + str(int(float(row['Pos']))) + row['Mut']
        lib = row['library']
        if key in assays.setdefault(lib, set()):
            raise ValueError('Duplicate inferred key')
        assays[lib].add(key)
    tables, hashes = load_sources()
    domains = []
    for domain, targets in COHORTS.items():
        wt = reference(tables[domain])
        cohorts = [set(prepare(tables[lib], wt)[0]) for lib in (domain,) + targets]
        direct_two = {k[1] for k in cohorts[1] & cohorts[2]}
        direct_three = {k[1] for k in cohorts[0] & cohorts[1] & cohorts[2]}
        inferred_two = assays[targets[0]] & assays[targets[1]]
        inferred_three = inferred_two & assays[domain + '_abundance']
        domains.append({
            'domain': domain,
            'direct_original_background_two_target': coverage(direct_two, wt),
            'direct_original_background_two_target_plus_quality': coverage(direct_three, wt),
            'source_inferred_two_target': coverage(inferred_two, wt),
            'source_inferred_two_target_plus_folding_label': coverage(inferred_three, wt),
        })
    result = {
        'schema_version': 1,
        'date': '2026-10-08',
        'novelty_claim': 'NONE',
        'scope': 'aggregate label support, not architecture performance or statistical precision',
        'family_components': 1,
        'target_contexts_per_domain': 2,
        'source_inferred_workbook_sha256': EXPECTED,
        'direct_member_sha256': hashes,
        'model_outputs_read': False,
        'training_run': False,
        'protected_data_read': False,
        'individual_mutations_or_scores_redistributed': False,
        'rank_assumptions': [
            'one fixed WT/background and one WT-to-nonWT edge per observed category',
            'two target contexts, common reference target, both centering gauges fixed',
            'each observed substitution supplies one independent interaction contrast',
            'algebraic rank does not establish measurement certainty or causal quality separation',
            'shared network parameters may extrapolate to unobserved categories without adding direct label identification',
        ],
        'domains': domains,
        'checks_passed': True,
    }
    Path(sys.argv[2]).write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print('AUDIT_JSON_BEGIN')
    print(json.dumps(result))
    print('AUDIT_JSON_END')


if __name__ == '__main__':
    main()
