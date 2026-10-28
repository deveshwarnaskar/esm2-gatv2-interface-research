from pathlib import Path
import json,random,collections,hashlib,statistics
repo=Path("/home/dev/v65-evidence-github-20261027")
out=repo/"results/v73_20261028"
p=out/"locked_family_D_per_complex.json"
rows=json.loads(p.read_text())
assert len(rows)==173
groups=collections.defaultdict(list)
for row in rows:
 diff=100*(row["recipes"]["disagreement_graph_25pct"]["interface"]-row["recipes"]["base_logit_ensemble"]["interface"])
 groups[str(row["family"])].append(diff)
assert len(groups)==20
families=sorted(groups)
rng=random.Random(20261028)
sim=[]
for _ in range(6000):
 sample=[x for f in (families[rng.randrange(len(families))] for i in families) for x in groups[f]]
 sim.append(sum(sample)/len(sample))
sim.sort()
d={"scope":"new V73 D only, 20 families 173 excluded examples",
 "n_complexes":173,"n_families":20,"mean_gain_pp":sum(x for xs in groups.values() for x in xs)/173,
 "positive_families":sum(sum(xs)/len(xs)>0 for xs in groups.values()),
 "negative_families":sum(sum(xs)/len(xs)<0 for xs in groups.values()),
 "unchanged_families":sum(sum(xs)/len(xs)==0 for xs in groups.values()),
 "descriptive_cluster_bootstrap_ci95_pp":[sim[149],sim[5849]],
 "bootstrap_resamples":6000,
 "warning":"Single new internal holdout, not original publisher TEST. Bootstrap is descriptive and pretraining contamination remains unverified."}
(out/"v73_fold_D_family_uncertainty.json").write_text(json.dumps(d,indent=2)+"\n")
with (out/"V73_FOURFOLD_CROSSFIT_ROBUSTNESS.md").open("a") as f:
 f.write("\n## Fourth-family-only uncertainty\n\n")
 f.write(f"Within V73's new 173-complex D holdout, mean interface gain {d['mean_gain_pp']:+.4f} pp across 20 family clusters. ")
 f.write(f"Family signs: {d['positive_families']} positive, {d['negative_families']} negative, {d['unchanged_families']} equal. ")
 f.write(f"Descriptive 6000x family-bootstrap interval: [{sim[149]:+.4f}, {sim[5849]:+.4f}] pp. ")
 f.write("The interval must not be interpreted as publisher-level external confirmation.\n")
print(json.dumps(d,indent=2))
