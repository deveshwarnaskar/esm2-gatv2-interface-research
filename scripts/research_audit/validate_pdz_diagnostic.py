"""Independent arithmetic checks on real PDZ aggregate reports and fold predictions."""
import hashlib
import json
import math
import numpy as np
from inspect_pdz_release import ROOT
from audit_pdz_matched_quality import COHORTS, load_sources, reference, prepare


def rank_definition(values):
    result = np.empty(len(values))
    ordered = sorted(range(len(values)),key=lambda i:values[i])
    i = 0
    while i<len(ordered):
        j=i+1
        while j<len(ordered) and values[ordered[j]]==values[ordered[i]]:
            j+=1
        for idx in ordered[i:j]:
            result[idx]=(i+j+1)/2
        i=j
    return result


def close(a,b):
    if not math.isclose(a,b,abs_tol=1e-12,rel_tol=1e-12):
        raise ValueError('Independent arithmetic disagreement')


def main():
    tables,_ = load_sources()  # checks all selected byte pins
    descriptive = json.loads((ROOT/'matched_quality_diagnostic.json').read_text())
    first = json.loads((ROOT/'matched_quality_diagnostic_initial.json').read_text())
    crossfit = json.loads((ROOT/'crossfitted_scalar_diagnostic.json').read_text())
    tests = []
    distinct_total = 0
    for domain,targets in COHORTS.items():
        wt = reference(tables[domain])
        data = [prepare(tables[lib],wt)[0] for lib in (domain,)+targets]
        matched = set(data[0])&set(data[1])&set(data[2])
        distinct_total += len({(k[1],k[2]) for k in matched})
        for block in sorted({k[0] for k in matched}):
            keys = sorted(k for k in matched if k[0]==block)
            q = np.asarray([data[0][k]['value'] for k in keys])
            y = np.asarray([data[1][k]['value']-data[2][k]['value'] for k in keys])
            positions = np.asarray([data[0][k]['position'] for k in keys])
            saved = next(x for x in descriptive['domains'][domain]['blocks'] if x['block']==block)
            old = next(x for x in first['domains'][domain]['blocks'] if x['block']==block)
            s = saved['statistics']['target_difference_versus_abundance']
            close(float(np.corrcoef(q,y)[0,1]),s['pearson'])
            close(float(np.corrcoef(rank_definition(q),rank_definition(y))[0,1]),s['spearman'])
            if saved['residue_positions']>1:
                for name in ('pearson_ci95','spearman_ci95'):
                    if s[name]!=old['statistics']['target_difference_versus_abundance'][name]:
                        raise ValueError('Nondegenerate frozen bootstrap stream changed')
            else:
                if s['pearson_ci95'] is not None or s['spearman_ci95'] is not None:
                    raise ValueError('One-cluster uncertainty not withheld')
            cf = next(x for x in crossfit['blocks'] if x['domain']==domain and x['block']==block)
            max_error = None
            if cf['eligible']:
                shuffled = np.unique(positions)
                np.random.default_rng(20261008).shuffle(shuffled)
                assignment = {int(p):i%5 for i,p in enumerate(shuffled)}
                digest=hashlib.sha256(json.dumps(assignment,sort_keys=True).encode()).hexdigest()
                if digest!=cf['position_fold_sha256']:
                    raise ValueError('Fold assignment digest differs')
                fold = np.asarray([assignment[int(p)] for p in positions])
                prediction = np.empty(len(q))
                baseline = np.empty(len(q))
                max_error = 0.0
                for f in range(5):
                    train,test=fold!=f,fold==f
                    if set(positions[train])&set(positions[test]):
                        raise ValueError('Position overlap')
                    cq,cy=q[train]-q[train].mean(),y[train]-y[train].mean()
                    slope=np.dot(cq,cy)/np.dot(cq,cq)
                    intercept=y[train].mean()-slope*q[train].mean()
                    prediction[test]=intercept+slope*q[test]
                    baseline[test]=y[train].mean()
                    coefficients=np.linalg.lstsq(np.column_stack([np.ones(train.sum()),q[train]]),y[train],rcond=None)[0]
                    alternative=coefficients[0]+coefficients[1]*q[test]
                    max_error=max(max_error,float(np.max(np.abs(prediction[test]-alternative))))
                close(float(np.mean((y-prediction)**2)),cf['abundance_regression']['oof_mse'])
                close(float(np.mean((y-baseline)**2)),cf['intercept_only']['oof_mse'])
                if max_error>1e-12:
                    raise ValueError('OLS methods disagree')
            tests.append({'domain':domain,'block':block,'independent_correlations_agree':True,
                          'bootstrap_stream_or_degenerate_guard_verified':True,
                          'crossfit_fold_and_mse_verified':bool(cf['eligible']),
                          'closed_form_vs_lstsq_max_prediction_difference':max_error})
    if distinct_total!=1578:
        raise ValueError('Distinct substitution total changed')
    report={'schema_version':1,'checks_passed':True,'distinct_substitutions':distinct_total,
            'selected_member_hashes_verified':True,'tests':tests,
            'scope':'arithmetic and fold consistency; not independent biological replication'}
    text=json.dumps(report,indent=2,sort_keys=True)+'\n'
    (ROOT/'validation.json').write_text(text)
    print('AUDIT_JSON_BEGIN')
    print(text)
    print('AUDIT_JSON_END')


if __name__ == '__main__':
    main()
