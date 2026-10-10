#!/usr/bin/env python3
"""Frozen Hsp90 six-context challenge; preparation and scoring are separate."""
from __future__ import annotations
import argparse
import hashlib
import json
import math
from pathlib import Path
import urllib.request
import zipfile
import xml.etree.ElementTree as ET

import numpy as np
from scipy.stats import rankdata
from interface_esm.acst import TransferExpert, default_experts, predict_profile, rank_probe_groups
from interface_esm.collaborative_completion import fit_source_factors, fold_in_profile

SEED = 20261010
AA = set('ACDEFGHIKLMNPQRSTVWY')
CONTEXTS = ['Standard', 'Nitrogen Depletion', 'Salt', 'Ethanol', 'Diamide', '37C']
SOURCES = {
 'elife-53810-fig1-data1-v2.xlsx': '8dcee7489a1b76e9dfc15f240e25bb4fde493e3bf4563d55119e10b4002ee8bf',
 'elife-53810-fig2-data1-v2.xlsx': 'dd7a1e6329a33833e3479eee994aba1078214714398e722c7cfdc0337fa80e2b',
}
COHORT_SHA = 'f1e3d8f45930e236b3cdc4e4cd7269a5a922dd3c1064f4cecd998de410e93e5e'
CF_GRID = [(r, l) for r in (1, 2, 3, 0) for l in (0.01, 0.1, 1.0, 10.0, 100.0)]
METRICS = ['panel_spearman', 'landscape_spearman', 'centered_rmse', 'top1', 'top3', 'top50_overlap']
NS = {'m': 'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}


def dump(path, obj):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + '\n')


def sheet_rows(path):
    with zipfile.ZipFile(path) as z:
        strings = ([''.join(t.itertext()) for t in ET.fromstring(z.read('xl/sharedStrings.xml'))]
                   if 'xl/sharedStrings.xml' in z.namelist() else [])
        root = ET.fromstring(z.read('xl/worksheets/sheet1.xml'))
    for row in root.find('m:sheetData', NS):
        cells = {}
        for c in row:
            col = 0
            for a in c.attrib['r']:
                if a.isalpha(): col = col * 26 + ord(a) - 64
            v = c.find('m:v', NS)
            val = '' if v is None else v.text
            if c.attrib.get('t') == 's': val = strings[int(val)]
            cells[col - 1] = val
        yield cells


def read_coefficients(path, expected_header):
    rows = iter(sheet_rows(path)); header = next(rows)
    if [header.get(i, '') for i in range(len(expected_header))] != expected_header:
        raise ValueError('source header mismatch')
    out = {}; rejected = 0
    for row in rows:
        w, pos, a = [row.get(i, '') for i in range(3)]
        if w not in AA or a not in AA or w == a: continue
        try:
            p = float(pos)
            if not p.is_integer() or not 2 <= p <= 709: raise ValueError('position')
            values = np.asarray([float(row.get(i, '')) for i in range(3, len(expected_header))])
        except (ValueError, TypeError):
            rejected += 1; continue
        if not np.isfinite(values).all(): rejected += 1; continue
        key = (int(p), w, a)
        if key in out: raise ValueError('duplicate mutation ID')
        out[key] = values
    return out, rejected


def prepare(cache):
    cache = Path(cache); cache.mkdir(parents=True, exist_ok=True)
    manifest = []
    for name, expected in SOURCES.items():
        path = cache / name
        url = 'https://cdn.elifesciences.org/articles/53810/' + name
        if not path.exists():
            data = urllib.request.urlopen(url, timeout=60).read()
            if hashlib.sha256(data).hexdigest() != expected: raise ValueError('download hash mismatch')
            path.write_bytes(data)
        raw = path.read_bytes()
        if hashlib.sha256(raw).hexdigest() != expected: raise ValueError('cache hash mismatch')
        manifest.append({'url': url, 'sha256': expected, 'bytes': len(raw)})
    base = ['WT aa', 'position', 'mutation']
    st, st_bad = read_coefficients(cache / list(SOURCES)[0], base + ['s (Standard rep1)', 's (Standard rep2)'])
    en, en_bad = read_coefficients(cache / list(SOURCES)[1], base + ['s (Nitrogen Depletion)', 's (Salt)', 's (Ethanol)', 's (Diamide)', 's (37°C)'])
    common = sorted(set(st) & set(en)); groups = {}
    for k in common: groups.setdefault(k[0], []).append(k)
    complete = {p: ks for p, ks in groups.items() if len(ks) == 19 and len({k[1] for k in ks}) == 1}
    keys = [k for p, ks in sorted(complete.items()) for k in ks]
    y = np.asarray([[st[k].mean(), *en[k]] for k in keys], dtype=float).T
    sha = hashlib.sha256(json.dumps(keys, separators=(',', ':')).encode()).hexdigest()
    if len(keys) != 9880 or len(complete) != 520 or sha != COHORT_SHA or y.shape != (6, 9880):
        raise ValueError('frozen cohort invariant failed; ABORT, no fallback')
    for i in range(6):
        for j in range(i):
            if np.array_equal(y[i], y[j]): raise ValueError('duplicate outcome context; ABORT')
            # Reject exact affine copies as well as byte-identical profiles.
            fit = np.linalg.lstsq(np.column_stack([np.ones(len(keys)), y[j]]), y[i], rcond=None)[0]
            if np.max(np.abs(y[i] - fit[0] - fit[1] * y[j])) < 1e-10:
                raise ValueError('affine duplicated context; ABORT')
    audit = {'status': 'QC_PASS', 'doi': '10.7554/eLife.53810', 'accession': 'PRJNA593726',
             'source_files': manifest, 'contexts': CONTEXTS, 'raw_finite_counts': [len(st), len(en)],
             'excluded_nonfinite_or_unparseable_counts': [st_bad, en_bad], 'common_mutations_before_complete_panels': len(common),
             'positions': sorted(complete), 'cohort_sha256': sha, 'n_positions': 520, 'n_mutations': 9880,
             'replicate_policy': 'mean of both finite Standard replicates, one context',
             'duplicate_contexts': False, 'affine_duplicate_contexts': False, 'outer_scores_read': False}
    return y, keys, audit


def panel_spearman(obs, pred):
    a = rankdata(np.asarray(obs).reshape(-1, 19), axis=1)
    b = rankdata(np.asarray(pred).reshape(-1, 19), axis=1)
    a -= a.mean(axis=1, keepdims=True); b -= b.mean(axis=1, keepdims=True)
    denom = np.sqrt(np.sum(a*a, axis=1) * np.sum(b*b, axis=1))
    return np.divide(np.sum(a*b, axis=1), denom, out=np.zeros(len(a)), where=denom > 0)


def rho(a, b):
    a = rankdata(a); b = rankdata(b); a -= a.mean(); b -= b.mean()
    den = np.sqrt(np.dot(a,a) * np.dot(b,b))
    return float(np.dot(a,b) / den) if den > 0 else 0.0


def support(x):
    groups = [np.arange(p * 19, (p + 1) * 19) for p in range(x.shape[1] // 19)]
    chosen = rank_probe_groups(x, groups)[0]
    cal = groups[chosen]
    query = np.setdiff1d(np.arange(x.shape[1]), cal)
    return chosen, cal, query


def contexts_for_training(y, train):
    out = []
    for held in train:
        source_ids = [j for j in train if j != held]
        x = y[source_ids]
        panel, cal, query = support(x)
        factors = {r: fit_source_factors(x, r) for r in (1, 2, 3, 0)}
        out.append((x, y[held, cal].copy(), y[held, query].copy(), cal, query, factors))
    return out


def choose(experts, inner, cf=False):
    scored = []
    for order, expert in enumerate(experts):
        vals = []
        for x, cal_y, query_y, cal, query, factors in inner:
            if cf:
                rank, lam = expert; mu, z = factors[rank]
                pred = fold_in_profile(mu, z, cal, cal_y, lam)
            else: pred = predict_profile(x, cal_y, cal, expert)
            vals.append(float(panel_spearman(query_y, pred[query]).mean()))
        scored.append((float(np.mean(vals)), order, expert))
    best = sorted(scored, key=lambda t: (-t[0], t[1]))[0]
    records = [{'candidate': [e[0], e[1]] if cf else [e.kind, e.parameter], 'inner_macro_panel_spearman': s}
               for s, _, e in scored]
    return best[2], records


def metrics(obs, pred):
    a = obs.reshape(-1, 19); b = pred.reshape(-1, 19)
    # Stable sorting resolves ties by the immutable mutation order.
    ia = np.argsort(-a, axis=1, kind='stable'); ib = np.argsort(-b, axis=1, kind='stable')
    oc = obs - obs.mean(); pc = pred - pred.mean()
    ta = set(np.argsort(-obs, kind='stable')[:50]); tb = set(np.argsort(-pred, kind='stable')[:50])
    return {'panel_spearman': float(panel_spearman(obs, pred).mean()),
            'landscape_spearman': rho(obs, pred), 'centered_rmse': float(np.sqrt(np.mean((oc-pc)**2))),
            'top1': float(np.mean(ia[:, 0] == ib[:, 0])),
            'top3': float(np.mean([len(set(u[:3]) & set(v[:3])) / 3 for u,v in zip(ia,ib)])),
            'top50_overlap': len(ta & tb) / 50.0}


def interval(values, draws):
    v = np.asarray(values); samples = v[draws].mean(axis=1)
    return {'mean': float(v.mean()), 'low': float(np.quantile(samples, .025)), 'high': float(np.quantile(samples, .975))}


def run(y, keys, audit, freeze_sha):
    families = {'ACST': list(default_experts()), 'CONSENSUS': [TransferExpert('CONSENSUS')],
                'NEAREST': [TransferExpert('NEAREST', 1)],
                'KNN': [TransferExpert('KNN', k) for k in (2,3,5,10)],
                'SOFTMAX': [TransferExpert('SOFTMAX', t) for t in (.1,1,10,100)],
                'RIDGE': [TransferExpert('FULL_RIDGE', l) for l in (.01,.1,1,10,100)]}
    arms = list(families) + ['SVD_CF']
    rows = []; panels = {a: [] for a in arms}; equivalence_max = 0.0
    for held, name in enumerate(CONTEXTS):
        train = [j for j in range(6) if j != held]
        inner = contexts_for_training(y, train)
        x = y[train]; chosen_panel, cal, query = support(x)
        cal_y = y[held, cal].copy()
        if len(cal) != 19 or len(query) != 9861 or set(cal) & set(query): raise ValueError('support/query mismatch')
        selections = {}; predictions = {}
        for arm, experts in families.items():
            expert, records = choose(experts, inner)
            selections[arm] = {'chosen': [expert.kind, expert.parameter], 'inner_scores': records}
            predictions[arm] = predict_profile(x, cal_y, cal, expert)
        expert, records = choose(CF_GRID, inner, cf=True)
        rank, lam = expert; mu,z = fit_source_factors(x, rank)
        predictions['SVD_CF'] = fold_in_profile(mu,z,cal,cal_y,lam)
        selections['SVD_CF'] = {'chosen': [rank,lam], 'inner_scores': records}
        mu, z = fit_source_factors(x)
        for l in (.01,.1,1,10,100):
            cf = fold_in_profile(mu,z,cal,cal_y,l)
            ridge = predict_profile(x,cal_y,cal,TransferExpert('FULL_RIDGE',l))
            equivalence_max = max(equivalence_max,float(np.max(np.abs(cf-ridge))))
        fold_metrics = {}
        for arm,pred in predictions.items():
            fold_metrics[arm] = metrics(y[held,query],pred[query])
            panels[arm].append(panel_spearman(y[held,query],pred[query]))
        rows.append({'held_context': name, 'source_contexts': [CONTEXTS[j] for j in train],
                     'calibration_position': keys[int(cal[0])][0], 'calibration_mutations': [keys[int(i)] for i in cal],
                     'n_calibration': 19,'n_query_mutations': 9861,'n_query_positions':519,'overlap':0,
                     'selection':selections,'metrics':fold_metrics})
        print('completed',name,flush=True)
    draws = np.random.default_rng(SEED).integers(0,6,size=(20000,6))
    boot = {a:{m:interval([r['metrics'][a][m] for r in rows],draws) for m in METRICS} for a in arms}
    comparisons = [('ACST','CONSENSUS'),('ACST','SVD_CF'),('SVD_CF','CONSENSUS')]
    paired = {a+'_minus_'+b:{m:interval([r['metrics'][a][m]-r['metrics'][b][m] for r in rows],draws)
                            for m in METRICS} for a,b in comparisons}
    # Secondary bootstrap: resample position panels WITHIN each named context.
    rng = np.random.default_rng(SEED + 1)
    conditional = {a:[] for a in arms}; conditional_diffs={a+'_minus_'+b:[] for a,b in comparisons}
    for _ in range(2000):
        indices = rng.integers(0,519,size=(6,519))
        vals = {a: float(np.take_along_axis(np.asarray(panels[a]),indices,axis=1).mean()) for a in arms}
        for a in arms:conditional[a].append(vals[a])
        for a,b in comparisons:conditional_diffs[a+'_minus_'+b].append(vals[a]-vals[b])
    cond = {k:{'low':float(np.quantile(v,.025)), 'high':float(np.quantile(v,.975))}
            for k,v in {**conditional,**conditional_diffs}.items()}
    gain = paired['ACST_minus_CONSENSUS']['panel_spearman']
    wins = sum(r['metrics']['ACST']['panel_spearman'] > r['metrics']['CONSENSUS']['panel_spearman'] for r in rows)
    cf_gain = paired['ACST_minus_SVD_CF']['panel_spearman']
    gates = {'absolute_lower_positive':boot['ACST']['panel_spearman']['low']>0,
             'paired_gain_at_least_0_01':gain['mean']>=.01,'paired_lower_positive':gain['low']>0,
             'at_least_5_of_6_context_wins':wins>=5,'support_query_and_source_qc':True}
    distinction = cf_gain['mean']>=.01 and cf_gain['low']>0
    return {'protocol_freeze_commit':freeze_sha,'status':'PASS' if all(gates.values()) else 'FAIL',
            'strict_gate_components':gates,'wins_vs_consensus':wins,'data':audit,'folds':rows,
            'bootstrap_context_cluster_20000_seed':SEED,'metrics_with_95pct_ci':boot,'paired_differences_with_95pct_ci':paired,
            'secondary_within_context_position_bootstrap_2000_seed':SEED+1,'conditional_panel_spearman_ci':cond,
            'acst_empirical_superiority_to_svd_cf':'PASS' if distinction else 'FAIL',
            'full_span_svd_ridge_max_absolute_error':equivalence_max,'mechanism_novelty':False,
            'interpretation_boundary':'six yeast growth environments, not six binding partners or de-novo success',
            'protected_final_holdout_opened':False,'existing_results_modified':False}


def main():
    p=argparse.ArgumentParser();p.add_argument('--cache',required=True);p.add_argument('--output',required=True)
    p.add_argument('--prepare-only',action='store_true');p.add_argument('--freeze-commit')
    args=p.parse_args()
    try:
        y,keys,audit=prepare(args.cache)
        if args.prepare_only:dump(args.output,audit);print('QC_PASS; outer scores not computed');return
        if not args.freeze_commit or len(args.freeze_commit)!=40:raise ValueError('published freeze commit required')
        obj=run(y,keys,audit,args.freeze_commit);dump(args.output,obj)
        print(json.dumps({'status':obj['status'],'metrics':obj['metrics_with_95pct_ci'],
                          'paired':obj['paired_differences_with_95pct_ci'],'wins':obj['wins_vs_consensus']}))
    except Exception as e:
        dump(args.output,{'status':'ABORT','reason':str(e),'no_fallback':True,'protected_final_holdout_opened':False})
        raise
if __name__=='__main__':main()
