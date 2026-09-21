"""PURPOSE: Canonical-20 metrics and paired family-level uncertainty.
BIOLOGICAL MEANING: Native recovery is reconstruction, not binding or a joint
whole-protein probability. A good alternative amino acid may differ from native.
INPUT: Logits [1,L+2,V], labels [1,L+2], mask [L], alphabet.
OUTPUT: Top-1/Top-5, NLL, perplexity, true log probabilities and aggregates.
SHAPES: Selected canonical log probabilities [M,20], labels [M], M=mask.sum().
MATH: NLL=-sum_i log p(a_i)/M; family macro=mean_f mean_examples(metric).
Paired delta=NLL_model-NLL_base; negative favors model. Bootstrap whole families.
PREREQUISITES: Softmax, log probabilities, weighted means, bootstrap sampling.
SOURCES: https://github.com/facebookresearch/esm
Efron bootstrap: https://doi.org/10.1214/aos/1176344552
"""
from collections import defaultdict
import math
import torch
from ..baselines import AA_ORDER, canonical_log_probs


def score(logits, labels, mask, alphabet):
    """Evaluate canonical-20 probabilities; training uses full vocabulary."""
    probs = canonical_log_probs(logits, alphabet)[mask]
    columns = labels.new_tensor([alphabet.get_idx(a) for a in AA_ORDER])
    truth = labels[0, 1:-1][mask]
    matches = truth[:, None] == columns
    if not matches.any(-1).all():
        raise ValueError("Labels must be canonical amino acids")
    return score_log_probs(probs, matches.long().argmax(-1))


def score_log_probs(probs, target):
    """External models use this boundary after explicit protocol mapping."""
    if probs.ndim != 2 or probs.shape != (len(target), 20) or not len(target):
        raise ValueError("Expected [M,20] and nonempty [M] labels")
    if not torch.isfinite(probs).all() or not torch.allclose(
            probs.logsumexp(-1), probs.new_zeros(len(target)), atol=1e-4):
        raise ValueError("Require normalized canonical log probabilities")
    if target.dtype != torch.long or target.min() < 0 or target.max() >= 20:
        raise ValueError("Invalid canonical labels")
    true = probs.gather(1, target[:, None]).squeeze(1)
    nll = -true.mean().item()
    top = probs.topk(5, dim=-1).indices
    return dict(n_masked=len(target), nll=nll, perplexity=math.exp(nll),
        top1=(top[:, 0] == target).float().mean().item(),
        top5=(top == target[:, None]).any(-1).float().mean().item(),
        true_log_probs=true.detach().cpu().tolist())


def aggregate(rows):
    if not rows or len({r["example_id"] for r in rows}) != len(rows):
        raise ValueError("Nonempty unique examples required")
    families = defaultdict(list)
    for row in rows:
        families[row["family"]].append(row)
    per_family = {f: {k: sum(r[k] for r in group)/len(group)
        for k in ("nll", "top1", "top5")} for f, group in sorted(families.items())}
    macro = {k: sum(r[k] for r in per_family.values())/len(per_family)
             for k in ("nll", "top1", "top5")}
    macro["perplexity"] = math.exp(macro["nll"])
    n = sum(r["n_masked"] for r in rows)
    micro = {k: sum(r[k]*r["n_masked"] for r in rows)/n
             for k in ("nll", "top1", "top5")}
    micro["perplexity"] = math.exp(micro["nll"])
    return dict(n_examples=len(rows), n_families=len(families), n_masked=n,
                family_macro=macro, residue_micro=micro, per_family=per_family)


def paired_difference(rows, base, *, seed=2026, resamples=2000):
    """Require identical IDs, families and masks; never silently inner-join."""
    if any(len({r["example_id"] for r in group}) != len(group) for group in (rows, base)):
        raise ValueError("Duplicate paired IDs")
    left, right = ({r["example_id"]: r for r in group} for group in (rows, base))
    if not left or left.keys() != right.keys():
        raise ValueError("Paired comparison requires identical nonempty examples")
    differences = defaultdict(list)
    for key in sorted(left):
        a, b = left[key], right[key]
        if a["family"] != b["family"] or a["positions"] != b["positions"]:
            raise ValueError("Paired family/mask mismatch")
        differences[a["family"]].append(a["nll"]-b["nll"])
    values = torch.tensor([sum(v)/len(v) for v in differences.values()], dtype=torch.float64)
    indices = torch.randint(len(values), (resamples, len(values)),
                            generator=torch.Generator().manual_seed(seed))
    interval = torch.quantile(values[indices].mean(-1),
                              torch.tensor([.025, .975], dtype=torch.float64)).tolist()
    return dict(delta_nll=values.mean().item(), geometry_utility=-values.mean().item(),
        ci95=interval, n_families=len(values), per_family=dict(zip(differences, values.tolist())),
        fraction_families_harmed=(values > 0).double().mean().item(),
        uncertainty_note="Family bootstrap, not seed uncertainty; tiny samples are exploratory")


def summarize_seeds(runs, base):
    """Average per-example metrics across seeds; report seed spread separately.

    These are means of metrics, not predictions from a probability ensemble.
    Confidence intervals resample families after averaging the seeds; three
    seeds alone cannot estimate training uncertainty precisely.
    """
    if not runs:
        raise ValueError("Need seed runs")
    for run in runs:
        paired_difference(run["rows"], base)
    maps = [{r["example_id"]: r for r in run["rows"]} for run in runs]
    rows = []
    for reference in base:
        key = reference["example_id"]
        row = dict(reference)
        for metric in ("nll", "top1", "top5"):
            row[metric] = sum(m[key][metric] for m in maps)/len(maps)
        row["perplexity"] = math.exp(row["nll"])
        row.pop("true_log_probs", None)
        rows.append(row)
    seed_nll = torch.tensor([aggregate(r["rows"])["family_macro"]["nll"] for r in runs], dtype=torch.float64)
    return dict(n_seeds=len(runs), metrics=aggregate(rows), paired_vs_base=paired_difference(rows, base),
                seed_nll_std=seed_nll.std().item() if len(runs)>1 else None)
