"""Descriptive original-background PDZ target contrasts versus measured abundance.

No sequence ranking/design or architecture training. Sources and endpoints must
be frozen before running. Outputs only aggregate statistics and provenance hashes.
"""
import csv
import hashlib
import io
import json
import math
import re
from collections import Counter, defaultdict
import numpy as np
from inspect_pdz_release import ROOT

AA = 'ACDEFGHIKLMNPQRSTVWY'
COHORTS = {'psd95_pdz2': ('psd95_pdz2_cript', 'psd95_pdz2_nmdar2a'),
           'nherf3_pdz1': ('nherf3_pdz1_dap-1', 'nherf3_pdz1_uhmk1')}
SEED, REPEATS = 20261008, 1000


def strip_native_stop(sequence):
    return sequence[:-1] if sequence.endswith('*') else sequence


def truth(value):
    return str(value).strip().lower() in ('true', 't', '1')


def load_sources():
    pins = json.loads((ROOT/'selected_source_pins.json').read_text())
    tables, hashes = {}, {}
    for pin in pins['selected_members']:
        raw = (ROOT/'selected_sources'/pin['path']).read_bytes()
        digest = hashlib.sha256(raw).hexdigest()
        if digest != pin['sha256']:
            raise ValueError('Selected source bytes changed')
        hashes[pin['path']] = digest
        if '/singles_fitness/' in pin['path']:
            library = pin['path'].split('singles_original_background_')[1][:-4]
            tables[library] = list(csv.DictReader(io.StringIO(raw.decode())))
    return tables, hashes


def reference(rows):
    refs = {strip_native_stop(r['aa_seq']) for r in rows if float(r['Nham_aa']) == 0}
    if len(refs) != 1:
        raise ValueError('Reference protein is missing or ambiguous')
    return refs.pop()


def prepare(rows, wt):
    audits = Counter(total_rows=len(rows))
    grouped = defaultdict(list)
    pattern = re.compile('^(['+AA+'])([0-9]+)(['+AA+'])$')
    for row in rows:
        if float(row['Nham_aa']) != 1:
            audits['not_single_aa'] += 1
            continue
        audits['source_annotated_single_rows'] += 1
        sequence = strip_native_stop(row['aa_seq'])
        if truth(row['indel']) or truth(row['STOP']) or any(a not in AA for a in sequence):
            audits['indel_stop_nonstandard'] += 1
            continue
        match = pattern.fullmatch(row['mut_id'])
        diffs = [(i+1,a,b) for i,(a,b) in enumerate(zip(wt,sequence)) if a != b]
        if len(wt) != len(sequence) or len(diffs) != 1 or match is None:
            audits['identity_or_annotation_failure'] += 1
            continue
        pos, old, new = diffs[0]
        if (old,pos,new) != (match[1],int(match[2]),match[3]):
            audits['identity_or_annotation_failure'] += 1
            continue
        try:
            value = float(row['fitness_norm'])
        except ValueError:
            audits['nonfinite_outcome'] += 1
            continue
        if not math.isfinite(value):
            audits['nonfinite_outcome'] += 1
            continue
        block = int(row['block'])
        key = (block, row['mut_id'], sequence)
        grouped[key].append({'value': value, 'position': pos})
    audits['ambiguous_duplicate_keys'] = sum(len(v)>1 for v in grouped.values())
    audits['rows_in_ambiguous_duplicate_keys'] = sum(len(v) for v in grouped.values() if len(v)>1)
    kept = {k:v[0] for k,v in grouped.items() if len(v)==1}
    audits['retained_unambiguous_single_rows'] = len(kept)
    audits['distinct_single_substitutions'] = len({(k[1],k[2]) for k in kept})
    return kept, dict(audits)


def ranks(x):
    _, inverse, counts = np.unique(x, return_inverse=True, return_counts=True)
    cumulative = np.cumsum(counts)
    means = cumulative-(counts-1)/2
    return means[inverse]


def pearson(x,y):
    a,b = np.asarray(x,dtype=float),np.asarray(y,dtype=float)
    a,b = a-a.mean(),b-b.mean()
    den = float(np.linalg.norm(a)*np.linalg.norm(b))
    return None if den <= 1e-15 else float(np.dot(a,b)/den)


def spearman(x,y):
    return pearson(ranks(x),ranks(y))


def statistics(q, first, second, positions, rng):
    difference = first-second
    output = {}
    for name,x in [('first_target',first),('second_target',second),('target_difference',difference)]:
        output[name+'_versus_abundance'] = {'pearson':pearson(x,q),'spearman':spearman(x,q)}
    groups = [np.flatnonzero(positions==p) for p in np.unique(positions)]
    boot = {'pearson': [], 'spearman': []}
    for _ in range(REPEATS):
        chosen = rng.integers(0,len(groups),size=len(groups))
        if len(groups)<2:
            continue  # preserve RNG stream, but do not publish a degenerate interval
        idx = np.concatenate([groups[i] for i in chosen])
        for name,fn in [('pearson',pearson),('spearman',spearman)]:
            val = fn(difference[idx],q[idx])
            if val is not None:
                boot[name].append(val)
    for name in boot:
        output['target_difference_versus_abundance'][name+'_ci95'] = (
            np.quantile(boot[name],[0.025,0.975]).tolist() if boot[name] else None)
        output['target_difference_versus_abundance'][name+'_valid_bootstraps'] = len(boot[name])
    output['target_difference_versus_abundance']['bootstrap_undefined_reason'] = (
        'one residue cluster cannot estimate residue-sampling uncertainty' if len(groups)<2 else None)
    centered_q, centered_d = q-q.mean(),difference-difference.mean()
    denominator = float(np.dot(centered_q,centered_q))
    if denominator > 1e-15:
        residual = centered_d-centered_q*float(np.dot(centered_d,centered_q))/denominator
        output['in_sample_ols_residual_versus_abundance_pearson'] = pearson(residual,q)
    else:
        output['in_sample_ols_residual_versus_abundance_pearson'] = None
    output['ols_scope'] = 'same-cohort algebraic comparator; no held-out or biological identification claim'
    return output


def main():
    tables, hashes = load_sources()
    report = {'schema_version':2,'novelty_claim':'NONE',
              'scope':'descriptive measured abundance and two-target fitness contrast; no design/training',
              'original_validation_or_final_holdout_used':False,
              'source_code_commit':'657054dda770465c108869e2b68e7035713c14b4',
              'record_id':15978782,'input_sha256':hashes,'numpy_version':np.__version__,
              'primary_join':'same single-AA substitution, exact full protein sequence, and library block',
              'modified_backgrounds_used':False,'coarse_binder_family_count':1,
              'protected_family_eligibility':'NOT_VERIFIED','fixed_backbone_structure_eligibility':'NOT_VERIFIED',
              'bootstrap':{'unit':'residue position within domain/block','seed':SEED,'repeats':REPEATS},
              'domains':{}}
    rng = np.random.default_rng(SEED)
    for domain, targets in COHORTS.items():
        wt = reference(tables[domain])
        if any(reference(tables[t])!=wt for t in targets):
            raise ValueError('Reference protein differs across target contexts')
        prepared, audits = {}, {}
        for lib in (domain,)+targets:
            prepared[lib], audits[lib] = prepare(tables[lib],wt)
        q, first, second = [prepared[x] for x in (domain,)+targets]
        target_pairs = set(first)&set(second)
        matched = target_pairs&set(q)
        keys = sorted(matched)
        domain_report = {'targets':list(targets),'reference_length':len(wt),
                         'reference_aa_sha256':hashlib.sha256(wt.encode()).hexdigest(),
                         'table_audits':audits,'two_target_matched_rows':len(target_pairs),
                         'two_target_and_abundance_matched_rows':len(matched),
                         'distinct_substitutions_with_abundance':len({(k[1],k[2]) for k in matched}),
                         'missing_abundance_for_two_target_rows':len(target_pairs-set(q)),
                         'matched_identity_sha256':hashlib.sha256(json.dumps(keys,separators=(',',':')).encode()).hexdigest(),
                         'blocks':[]}
        for block in sorted({k[0] for k in keys}):
            block_keys = [k for k in keys if k[0]==block]
            pos = np.asarray([q[k]['position'] for k in block_keys])
            quality = np.asarray([q[k]['value'] for k in block_keys])
            t1 = np.asarray([first[k]['value'] for k in block_keys])
            t2 = np.asarray([second[k]['value'] for k in block_keys])
            stats = statistics(quality,t1,t2,pos,rng) if len(block_keys)>=3 else {'undefined':'fewer than three rows'}
            domain_report['blocks'].append({'block':block,'matched_rows':len(block_keys),
                                            'residue_positions':len(set(pos)), 'statistics':stats})
        report['domains'][domain] = domain_report
    report['caveats'] = ['fitness is a growth/selection proxy, not direct affinity',
                         'normalization was fitted by source authors, not an independent validation split',
                         'abundance is an experimentally observed proxy, not complete protein quality',
                         'correlation cannot distinguish assay nonlinearity from real coupled effects',
                         'one family and no family-transfer evidence',
                         'in-sample decorrelation is tautological']
    text = json.dumps(report,indent=2,sort_keys=True)+'\n'
    (ROOT/'matched_quality_diagnostic.json').write_text(text)
    print('AUDIT_JSON_BEGIN')
    print(text)
    print('AUDIT_JSON_END')


if __name__ == '__main__':
    main()
