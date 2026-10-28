"""Post-hoc descriptive robustness audit of the *frozen* V72-selected recipe.

Cross-fitted predictions: all 935 original FIT examples evaluated only using
models excluding the example's entire family. No retraining, no raw sequence
access, no original VAL or final publisher TEST access.
"""
from pathlib import Path
import collections,hashlib,json,random,statistics
ROOT=Path("/home/dev/v65-evidence-github-20261027")
out=ROOT/"results/v73_20261028"
folds={}
for fold in "ABCD":
 p=(ROOT/f"results/v71_20261028/ensemble_per_complex/v71_{fold}_heldout_per_complex.json"
    if fold!="D" else out/"locked_family_D_per_complex.json")
 rs=json.loads(p.read_text())
 folds[fold]=rs
 assert len(rs)=={"A":189,"B":178,"C":395,"D":173}[fold]
allrows=[]
for fold,items in folds.items():
 for r in items:
  a=r["recipes"]["base_logit_ensemble"]
  b=r["recipes"]["disagreement_graph_25pct"]
  allrows.append({
   "fold":fold,"id":r["id"],"family":str(r["family"]),
   "interface_pp":100*(b["interface"]-a["interface"]),
   "full_pp":100*(b["full"]-a["full"]),
   "contact_nll_delta":b["contact_nll"]-a["contact_nll"],
   "baseline_interface":a["interface"],"gated_interface":b["interface"],
  })
assert len(allrows)==935
assert len({r["id"] for r in allrows})==935
fam=collections.defaultdict(list)
for r in allrows:fam[r["family"]].append(r)
assert len(fam)==44
for f,rows in folds.items():
 assert not ({r["family"] for r in rows}&
             {x["family"] for x in allrows if x["fold"]!=f})
def avg(xs):return sum(xs)/len(xs)
def stats(rows):
 return {
  "number_examples":len(rows),
  "family_clusters":len({r["family"] for r in rows}),
  "macro_baseline_interface_pct":100*avg([r["baseline_interface"] for r in rows]),
  "macro_gated_interface_pct":100*avg([r["gated_interface"] for r in rows]),
  "macro_paired_interface_gain_pp":avg([r["interface_pp"] for r in rows]),
  "macro_paired_full_gain_pp":avg([r["full_pp"] for r in rows]),
  "macro_contact_nll_change":avg([r["contact_nll_delta"] for r in rows]),
  "fraction_complexes_interface_gain_positive":avg([r["interface_pp"]>0 for r in rows]),
  "fraction_complexes_interface_loss_negative":avg([r["interface_pp"]<0 for r in rows])
 }
rng=random.Random(20261028)
families=sorted(fam)
sampled=[]
balanced=[]
for _ in range(6000):
 drawn=[families[rng.randrange(len(families))] for _ in families]
 # cluster bootstrap where family is sampled with replacement, all associated rows.
 copied=[r for f in drawn for r in fam[f]]
 sampled.append(avg([r["interface_pp"] for r in copied]))
 balanced.append(avg([avg([r["interface_pp"] for r in fam[f]]) for f in drawn]))
sampled.sort()
balanced.sort()
outcome={
 "status":"V73_POSTHOC_DESCRIPTIVE_CROSSFIT_ROBUSTNESS",
 "original_fit_only":True,"publisher_test_accessed":False,"original_128_dev_val_accessed":False,
 "no_training":True,
 "recipe":"V72 locked two-seed no-graph disagreement-gated positive 25% graph",
 "folds":{fold:stats(items) for fold,items in
       ((f,[r for r in allrows if r["fold"]==f]) for f in "ABCD")},
 "all_935_crossfit":stats(allrows),
 "families":len(families),
 "macro_family_average_gain_pp":avg([avg([r["interface_pp"] for r in rows]) for rows in fam.values()]),
 "positive_family_count":sum(avg([r["interface_pp"] for r in rows])>0 for rows in fam.values()),
 "negative_family_count":sum(avg([r["interface_pp"] for r in rows])<0 for rows in fam.values()),
 "exact_zero_family_count":sum(avg([r["interface_pp"] for r in rows])==0 for rows in fam.values()),
 "descriptive_cluster_bootstrap_95_macro_complex_gain_pp":[sampled[149],sampled[5849]],
 "descriptive_cluster_bootstrap_95_macro_family_gain_pp":[balanced[149],balanced[5849]],
 "bootstrap_resamples":6000,
 "limitations":"Recipe chosen on A/B/C heldout folds, so all-fold bootstrap intervals are selection-contaminated and descriptive only. D is additional locked-rule confirmation, not untouched independent publisher TEST. Shared pretraining and train-set overlap across folds. No de novo binding evidence."
}
(out/"v73_fourfold_crossfit_robustness.json").write_text(json.dumps(outcome,indent=2)+"\n")
lines=[
 "# V73 descriptive four-fold family cross-fitting audit",
 "",
 "Audits the same fixed selected disagreement graph rule against matching no-graph logit averages on the entire original 935 FIT samples, using model checkpoints trained **excluding each evaluated family**.",
 "This audit uses frozen per-complex metrics only; it does not retrain models or touch the separately visited 128-development-VAL or sealed original publisher TEST.",
 "",
 "| Heldout family fold | Complexes | Families | Base interface | Gated interface | Pairwise gain |",
 "|---|---:|---:|---:|---:|---:|"
]
for f in "ABCD":
 d=outcome["folds"][f]
 lines.append(f"| {f} | {d['number_examples']} | {d['family_clusters']} | "
              f"{d['macro_baseline_interface_pct']:.3f}% | {d['macro_gated_interface_pct']:.3f}% | "
              f"{d['macro_paired_interface_gain_pp']:+.3f} pp |")
d=outcome["all_935_crossfit"]
lines+=["",
 f"**All 935 cross-fitted per-complex macro interface:** base {d['macro_baseline_interface_pct']:.4f}% "
 f"vs gated {d['macro_gated_interface_pct']:.4f}%, paired gain **{d['macro_paired_interface_gain_pp']:+.4f} pp**.",
 f"Macro full-sequence gain {d['macro_paired_full_gain_pp']:+.4f} pp; contact NLL change {d['macro_contact_nll_change']:+.5f}.",
 f"Macro **equal-family-weight** interface gain across 44 families: {outcome['macro_family_average_gain_pp']:+.4f} pp.",
 f"Family signs: {outcome['positive_family_count']} positive, {outcome['negative_family_count']} negative, {outcome['exact_zero_family_count']} equal.",
 f"Descriptive 6000x family-bootstrap 95% macro-complex interval: [{sampled[149]:+.4f}, {sampled[5849]:+.4f}] pp.",
 f"Descriptive 6000x family-bootstrap 95% equal-family interval: [{balanced[149]:+.4f}, {balanced[5849]:+.4f}] pp.",
 "",
 "## Selection and scientific limitations",
 "The V71 recipe was selected based on the A/B/C panels from multiple frozen alternatives; including these panels in a new bootstrap does NOT make the interval a valid independent post-selection confidence interval. D was precommitted as a distinct fourth-family test, and is stronger than rerunning A/B/C.",
 "Each family's model was trained excluding that family, but two seeds and fold training sets overlap. The exact publisher independent TEST is still untouched and encrypted. Pretraining overlap unverified.",
 "All observed improvements concern *native sequence recovery on solved complex backbones*, not measured affinity or de novo binder activity. The additional graph module remains a custom, single-head GATv2-style mechanism. No proven global novelty.",
 "All previous V65–V70 negative results preserved; this is not a justification for changing holdout rules."
]
(out/"V73_FOURFOLD_CROSSFIT_ROBUSTNESS.md").write_text("\n".join(lines)+"\n")
print("RESULTS",json.dumps({k:outcome[k] for k in (
 "all_935_crossfit","macro_family_average_gain_pp",
 "descriptive_cluster_bootstrap_95_macro_complex_gain_pp",
 "descriptive_cluster_bootstrap_95_macro_family_gain_pp",
 "positive_family_count","negative_family_count","exact_zero_family_count")},indent=2))
