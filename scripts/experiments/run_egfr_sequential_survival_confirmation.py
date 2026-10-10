#!/usr/bin/env python3
from __future__ import annotations

import argparse, csv, hashlib, json, random
from collections import Counter
from pathlib import Path
import numpy as np
import torch
from torch import nn

torch.set_num_threads(1)

SEED = 20261009
MIN_USER_ROWS = 5
STEPS = 2000
LR = 1e-2
WEIGHT_DECAY = 1e-3
BOOTSTRAPS = 20000
AA20 = 'ACDEFGHIKLMNPQRSTVWY'
HYDRO = set('AVILMFWY')
AROM = set('FWY')


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def features(seq: str) -> list[float]:
    s = ''.join(a for a in str(seq).strip().upper() if a in AA20)
    n = max(len(s), 1)
    c = Counter(s)
    f = [c[a] / n for a in AA20]
    f += [
        len(s) / 100.0,
        (c['K'] + c['E']) / n,
        (c['D'] + c['E']) / n,
        (c['K'] + c['R']) / n,
        sum(c[a] for a in HYDRO) / n,
        sum(c[a] for a in AROM) / n,
        c['G'] / n,
        c['P'] / n,
        c['C'] / n,
    ]
    return f


def load(path: Path):
    rows = []
    raw_counts = Counter()
    expression_counts = Counter()
    binding_counts = Counter()
    with path.open(encoding='utf-8-sig', newline='') as f:
        for r in csv.DictReader(f):
            user = (r.get('username') or '').strip()
            seq = (r.get('sequence') or '').strip()
            expression = (r.get('expression') or '').strip().lower()
            binding = (r.get('binding') or '').strip().lower()
            if not user or not seq:
                continue
            raw_counts[user] += 1
            expression_counts[expression] += 1
            binding_counts[binding] += 1
            if expression not in {'none', 'low', 'medium', 'high'}:
                raise ValueError(f'unexpected expression label: {expression!r}')
            expressed = int(expression != 'none')
            if expressed:
                if binding not in {'true', 'false'}:
                    raise ValueError(f'expressed row has non-binary binding label: {binding!r}')
                bound = int(binding == 'true')
            else:
                if binding not in {'unknown', ''}:
                    raise ValueError(f'non-expressed row has unexpected binding label: {binding!r}')
                bound = 0
            rows.append({'user': user, 'x': features(seq), 'expressed': expressed, 'bound': bound})
    allowed = {u for u, n in raw_counts.items() if n >= MIN_USER_ROWS}
    eligible = [r for r in rows if r['user'] in allowed]
    return eligible, dict(sorted(raw_counts.items())), dict(sorted(expression_counts.items())), dict(sorted(binding_counts.items()))


def seed_all(seed=SEED):
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)


def standardize(train_x, test_x):
    mu = train_x.mean(0)
    sd = train_x.std(0, unbiased=False)
    sd = torch.where(sd < 1e-8, torch.ones_like(sd), sd)
    return (train_x - mu) / sd, (test_x - mu) / sd


class LinearFinal(nn.Module):
    def __init__(self, d):
        super().__init__()
        self.out = nn.Linear(d, 1)
    def forward(self, x):
        return self.out(x).squeeze(-1)


class CapacityFinal(nn.Module):
    def __init__(self, d):
        super().__init__()
        self.h = nn.Linear(d, 2)
        self.out = nn.Linear(2, 1)
    def forward(self, x):
        return self.out(torch.tanh(self.h(x))).squeeze(-1)


class Sequential(nn.Module):
    def __init__(self, d):
        super().__init__()
        self.express = nn.Linear(d, 1)
        self.conditional = nn.Linear(d, 1)
    def logits(self, x):
        return self.express(x).squeeze(-1), self.conditional(x).squeeze(-1)
    def final_prob(self, x):
        e, b = self.logits(x)
        return torch.sigmoid(e) * torch.sigmoid(b)


def train_direct(model, x, y):
    seed_all()
    opt = torch.optim.Adam(model.parameters(), lr=LR, weight_decay=WEIGHT_DECAY)
    bce = nn.BCEWithLogitsLoss()
    for _ in range(STEPS):
        opt.zero_grad(set_to_none=True)
        loss = bce(model(x), y)
        loss.backward()
        opt.step()
    return model


def train_seq(model, x, expressed, bound):
    seed_all()
    opt = torch.optim.Adam(model.parameters(), lr=LR, weight_decay=WEIGHT_DECAY)
    bce = nn.BCEWithLogitsLoss()
    mask = expressed > 0.5
    if not bool(mask.any()):
        raise RuntimeError('no expressed rows in training fold')
    for _ in range(STEPS):
        opt.zero_grad(set_to_none=True)
        le, lb = model.logits(x)
        loss = bce(le, expressed) + bce(lb[mask], bound[mask])
        loss.backward()
        opt.step()
    return model


def logloss(y, p):
    p = np.clip(np.asarray(p, float), 1e-9, 1 - 1e-9)
    y = np.asarray(y, float)
    return float(-np.mean(y * np.log(p) + (1 - y) * np.log(1 - p)))


def auc(y, p):
    y = np.asarray(y, int)
    p = np.asarray(p, float)
    n1 = int(y.sum())
    n0 = len(y) - n1
    if n1 == 0 or n0 == 0:
        return None
    order = np.argsort(p, kind='mergesort')
    ranks = np.empty(len(p), float)
    i = 0
    while i < len(order):
        j = i + 1
        while j < len(order) and p[order[j]] == p[order[i]]:
            j += 1
        ranks[order[i:j]] = (i + 1 + j) / 2.0
        i = j
    return float((ranks[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def bootstrap(deltas):
    vals = np.asarray(list(deltas.values()), float)
    rng = np.random.default_rng(SEED)
    reps = np.empty(BOOTSTRAPS, float)
    for i in range(BOOTSTRAPS):
        reps[i] = rng.choice(vals, size=len(vals), replace=True).mean()
    lo, hi = np.quantile(reps, [.025, .975])
    return {'observed_mean': float(vals.mean()), 'ci95': [float(lo), float(hi)], 'username_count': len(vals), 'repeats': BOOTSTRAPS, 'seed': SEED}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--data', type=Path, required=True)
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args()

    rows, raw_counts, expression_counts, binding_counts = load(args.data)
    users = sorted({r['user'] for r in rows})
    if len(users) < 2:
        raise RuntimeError('fewer than two eligible usernames')
    d = len(rows[0]['x'])
    arms = {a: {'users': {}, 'all_y': [], 'all_p': []} for a in ['A_direct_linear', 'B_direct_capacity', 'C_sequential_survival']}

    for user in users:
        tr = [r for r in rows if r['user'] != user]
        te = [r for r in rows if r['user'] == user]
        xtr = torch.tensor(np.asarray([r['x'] for r in tr]), dtype=torch.float32)
        xte = torch.tensor(np.asarray([r['x'] for r in te]), dtype=torch.float32)
        xtr, xte = standardize(xtr, xte)
        ytr = torch.tensor([r['bound'] for r in tr], dtype=torch.float32)
        yte = np.asarray([r['bound'] for r in te], float)
        etr = torch.tensor([r['expressed'] for r in tr], dtype=torch.float32)
        btr = torch.tensor([r['bound'] for r in tr], dtype=torch.float32)

        seed_all(); A = train_direct(LinearFinal(d), xtr, ytr)
        seed_all(); B = train_direct(CapacityFinal(d), xtr, ytr)
        seed_all(); C = train_seq(Sequential(d), xtr, etr, btr)

        with torch.no_grad():
            pred = {
                'A_direct_linear': torch.sigmoid(A(xte)).numpy(),
                'B_direct_capacity': torch.sigmoid(B(xte)).numpy(),
                'C_sequential_survival': C.final_prob(xte).numpy(),
            }
        for arm, p in pred.items():
            arms[arm]['users'][user] = {'n': len(te), 'positives': int(yte.sum()), 'log_loss': logloss(yte, p), 'auc': auc(yte, p)}
            arms[arm]['all_y'] += yte.tolist()
            arms[arm]['all_p'] += p.tolist()

    for arm in arms:
        vals = [v['log_loss'] for v in arms[arm]['users'].values()]
        arms[arm]['username_macro_log_loss'] = float(np.mean(vals))
        arms[arm]['row_log_loss'] = logloss(arms[arm]['all_y'], arms[arm]['all_p'])
        arms[arm]['row_auc'] = auc(arms[arm]['all_y'], arms[arm]['all_p'])
        del arms[arm]['all_y']; del arms[arm]['all_p']

    deltas = {u: arms['C_sequential_survival']['users'][u]['log_loss'] - arms['B_direct_capacity']['users'][u]['log_loss'] for u in users}
    boot = bootstrap(deltas)
    frac = float(np.mean([x < 0 for x in deltas.values()]))
    checks = {
        'C_beats_B_macro': arms['C_sequential_survival']['username_macro_log_loss'] < arms['B_direct_capacity']['username_macro_log_loss'],
        'C_beats_A_macro': arms['C_sequential_survival']['username_macro_log_loss'] < arms['A_direct_linear']['username_macro_log_loss'],
        'bootstrap_upper_below_zero': boot['ci95'][1] < 0,
        'at_least_60pct_users_improve': frac >= 0.60,
    }
    passed = all(checks.values())
    result = {
        'schema_version': 1,
        'status': 'EGFR_SEQUENTIAL_SURVIVAL_CONFIRMATION_PASS' if passed else 'EGFR_SEQUENTIAL_SURVIVAL_CONFIRMATION_FAIL',
        'novelty_claim': 'NONE',
        'protected_holdout_opened': False,
        'source': {'path': str(args.data), 'sha256': sha256(args.data)},
        'config': {'seed': SEED, 'min_username_rows': MIN_USER_ROWS, 'steps': STEPS, 'learning_rate': LR, 'weight_decay': WEIGHT_DECAY, 'feature_dim': d},
        'eligible_rows': len(rows),
        'eligible_usernames': len(users),
        'raw_counts_by_username': raw_counts,
        'expression_counts': expression_counts,
        'binding_counts': binding_counts,
        'arms': arms,
        'C_minus_B_per_username': deltas,
        'C_minus_B_bootstrap': boot,
        'fraction_users_C_beats_B': frac,
        'checks': checks,
        'passed': passed,
        'decision': 'advance to exact mechanism prior-art audit and design-logit integration gate' if passed else 'do not advance the sequential-survival mechanism from CD20 to architecture integration',
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps({
        'status': result['status'],
        'eligible_rows': len(rows),
        'users': len(users),
        'A': arms['A_direct_linear']['username_macro_log_loss'],
        'B': arms['B_direct_capacity']['username_macro_log_loss'],
        'C': arms['C_sequential_survival']['username_macro_log_loss'],
        'bootstrap': boot,
        'fraction_users_C_beats_B': frac,
        'checks': checks,
    }, sort_keys=True))


if __name__ == '__main__':
    main()
