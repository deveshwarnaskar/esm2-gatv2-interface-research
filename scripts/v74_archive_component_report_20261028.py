"""V74 compile frozen component-only evaluation with historical same-panel versions.

No model training or underlying train/test datasets opened. This reads only
saved validation metrics and user-requested inference-only comparison outputs.
"""
from pathlib import Path
import json,hashlib,statistics,random,collections,shutil
repo=Path("/home/dev/v65-evidence-github-20261027")
base=repo/"results"
src=Path("/mnt/d/V74_Validation_Only_20261028")
out=base/"v74_20261028"
out.mkdir(exist_ok=True,parents=True)
new=json.loads((src/"v74_frozen_component_results.json").read_text())
details=json.loads((src/"v74_component_per_complex.json").read_text())
v65=json.loads((base/"v65_20261027/validation_accuracy_report.json").read_text())
v65rep=json.loads((base/"v65_20261027/replication/validation_report.json").read_text())
v66=json.loads((base/"v66_20261027/validation_report.json").read_text())
v68=json.loads((base/"v68_20261028/trained_local_frame/validation_report.json").read_text())
v69=json.loads((base/"v69_20261028/validation_report.json").read_text())
v72=json.loads((base/"v72_20261028/frozen_validation_report.json").read_text())
assert new["status"]=="V74_FROZEN_COMPONENT_DIAGNOSTIC_COMPLETE" and new["validation_count"]==128
assert not new["model_weights_updated"] and not new["fit_data_read"] and not new["publisher_final_test_read"]
assert len(details)==128 and len({r["id"] for r in details})==128
assert abs(new["scores"]["cmlm_only"]["macro_interface_percent"]-v65["accuracy"]["cmlm"]["interface_accuracy_pct"])<1e-5
assert abs(new["scores"]["cmlm_only"]["macro_full_percent"]-v65["accuracy"]["cmlm"]["full_accuracy_pct"])<1e-5
assert new["validation_sha256"]==v65["validation_fouratom_sha256"]
def mean(vals):return statistics.mean(vals)
def four(report,arm,kind,metric):
 keys=[f"{s}_{arm}" for s in (11,23,37,51)]
 return 100*mean(report[kind][k][metric] for k in keys)
def sha(p):
 h=hashlib.sha256()
 with p.open("rb") as f:
  for x in iter(lambda:f.read(1048576),b""):h.update(x)
 return h.hexdigest()
raw={
 src/"v74_frozen_component_results.json":out/"frozen_component_results.json",
 src/"v74_component_per_complex.json":out/"frozen_component_per_complex.json",
 src/"v74_eval.log":out/"execution_log.txt",
}
files={}
for before,after in raw.items():
 assert before.is_file()
 shutil.copy2(before,after)
 files[str(after.relative_to(repo))]={"sha256":sha(after),"bytes":after.stat().st_size}
rows=[]
def push(name,accuracy,full,kind,note,source):
 rows.append({"name":name,"interface_pct":float(accuracy),"full_pct":float(full),"category":kind,"note":note,"source":source})
for nm,label,explain in [
 ("esm2_all_masked_only","ESM-2 only, all masked","Only binder length; no antigen sequence, binder sequence or structure. Weak diagnostic, not a fair structure-conditioned baseline."),
 ("esm2_CMLM_guess_masked_context","ESM-2 conditional on CMLM guesses","CMLM guesses in other 80 percent positions; scored position masked; not independent of CMLM."),
 ("cmlm_only","ProteinMPNN-CMLM only","Native solved complex backbone + known antigen sequence, native binder AA masked."),
 ("cmlm_plus_esm2_fixed_half","Frozen CMLM + frozen ESM-2 direct 50/50 log-score blend","No trained correction, ESM2 contextual predictions from masked CMLM pseudo-sequence; coefficients fixed in advance.")
]:
 d=new["scores"][nm]
 push(label,d["macro_interface_percent"],d["macro_full_percent"],"V74 new frozen inference-only",explain,"results/v74_20261028/frozen_component_results.json")
push("V65 CMLM + frozen ESM2 + trained correction (no graph), 4-seed mean",
 four(v65rep,"no_graph","seed_results","interface_accuracy"),four(v65rep,"no_graph","seed_results","full_accuracy"),
 "trained correction", "Four FIT-trained runs with frozen foundation models; no graph. Scores are percent values derived from raw 0-1 proportions.",
 "results/v65_20261027/replication/validation_report.json")
for arm in ("mean","gatv2"):
 push(f"V65 CMLM + ESM2 + correction + {arm}, 4-seed mean",
  four(v65rep,arm,"seed_results","interface_accuracy"),
  four(v65rep,arm,"seed_results","full_accuracy"),"trained graph", "Original global XYZ graph; four-seed average.",
  "results/v65_20261027/replication/validation_report.json")
for arm in ("mean","gatv2"):
 push(f"V66 repaired graph {arm}, 4-seed mean",
  four(v66,arm,"per_seed_models","interface_accuracy"),
  four(v66,arm,"per_seed_models","full_accuracy"),"trained graph",
  "Zero no-antigen-neighbor message correction; four-seed average.",
  "results/v66_20261027/validation_report.json")
push("V68 rotation-invariant local-frame GATv2, 4-seed mean",
 four(v68,"v68_local_gatv2","models","macro_interface"),
 four(v68,"v68_local_gatv2","models","macro_full"),"trained graph",
 "Binder N-CA-C local-frame geometric edge directions; four-seed average.","results/v68_20261028/trained_local_frame/validation_report.json")
for arm in ("aligned","shuffled"):
 push(f"V69 trained signed gate {arm}, 4-seed mean",
  four(v69,arm,"models","macro_interface"),
  four(v69,arm,"models","macro_full"),"trained gated graph",
  "Frozen previously trained no-graph base + new signed graph residual; shuffled is negative control.",
  "results/v69_20261028/validation_report.json")
for entry in v72["model_scores"]:
 push("V72 "+entry["model"],entry["interface_percent"],entry["full_percent"],
  "final fixed ensemble",
  "Predictions combined from multiple pretrained/CMLM/ESM2-correction checkpoints. Ensemble accuracy differs from individual-model mean.",
  "results/v72_20261028/frozen_validation_report.json")
gains={
 "frozen_fusion_minus_cmlm_interface_pp":
  new["scores"]["cmlm_plus_esm2_fixed_half"]["macro_interface_percent"]-new["scores"]["cmlm_only"]["macro_interface_percent"],
 "frozen_fusion_minus_cmlm_full_pp":
  new["scores"]["cmlm_plus_esm2_fixed_half"]["macro_full_percent"]-new["scores"]["cmlm_only"]["macro_full_percent"],
 "trained_no_graph_minus_cmlm_interface_pp":
  next(r["interface_pct"] for r in rows if r["name"].startswith("V65 CMLM + frozen ESM2 + trained correction"))-new["scores"]["cmlm_only"]["macro_interface_percent"],
 "final_gated_minus_2_seed_no_graph_interface_pp":
  next(r["interface_pct"] for r in rows if r["name"]=="V72 disagreement_gated_25pct_graph")-
  next(r["interface_pct"] for r in rows if r["name"]=="V72 no_graph_2_seed")
}
# Paired descriptive bootstrap (NOT independent): frozen fusion vs CMLM
group=collections.defaultdict(list)
for d in details:
 group[str(d["family"])].append(d["cmlm_plus_esm2_fixed_half"]["interface"]-d["cmlm_only"]["interface"])
fam=sorted(group)
rng=random.Random(20261028)
draws=[]
for _ in range(2000):
 chosen=[fam[rng.randrange(len(fam))] for f in fam]
 items=[y for f in chosen for y in group[f]]
 draws.append(100*mean(items))
draws.sort()
summary={
 "status":"V74_COMPONENT_MATRIX_ARCHIVED",
 "development_validation_n":128,"publisher_test_accessed":False,
 "FIT_training_accessed":False,"weights_updated":False,
 "used_previously_visited_development_validation":True,
 "results":rows,"key_gains":gains,
 "frozen_fusion_minus_cmlm_descriptive_family_bootstrap_95_pp":[draws[49],draws[1949]],
 "family_clusters":len(fam),
 "unmeasured_matched_ablations":[
  "ESM2 plus a trainable correction network without CMLM needs an entirely different train-only model.",
  "ProteinMPNN-CMLM plus trainable structural correction without ESM2 was not separately trained on FIT.",
  "Structural projection layer versus correction head contribution not causally isolated by original V65 training."
 ],
 "artifact_sha256":files,
 "caution":"ESM2 all-masked standalone is a deliberately context-free and non-comparable reference, not protein model quality. ESM2 mask-group rescore is CMLM-guided. Validity on independent publisher TEST or generated binders unmeasured."
}
(out/"component_comparison_matrix.json").write_text(json.dumps(summary,indent=2)+"\n")
lines=[
 "# V74 validation-only complete component comparison",
 "",
 "### Dataset and integrity",
 "",
 "All scores on the SAME 128 SAbDab2 development-VALIDATION complexes previously used in V65–V72. Original FIT/train not read by V74 and original publisher TEST never opened/scored, weights never updated.",
 f"Frozen V74 run time {new['seconds']:.1f}s. CMLM reproduced historical V65 results exactly (interface/full macro).",
 "",
 "### Measured interface and full native amino acid recovery",
 "",
 "| Method | Interface | Full sequence | Interpretation |",
 "|---|---:|---:|---|"
]
for r in rows:
 lines.append(f"| {r['name']} | {r['interface_pct']:.3f}% | {r['full_pct']:.3f}% | {r['category']} |")
lines+=["","### Fixed frozen baseline findings",
 f"- Direct frozen CMLM/ESM2 50/50 blend vs CMLM alone: **{gains['frozen_fusion_minus_cmlm_interface_pp']:+.3f} percentage points interface** and **{gains['frozen_fusion_minus_cmlm_full_pp']:+.3f} pp full**.",
 f"- Family-cluster descriptive bootstrap (2000 resamples, previously visited VAL) for the frozen fusion minus CMLM interface: [{draws[49]:+.3f},{draws[1949]:+.3f}] pp.",
 f"- FIT-trained no-graph structural correction with frozen pretrained CMLM+ESM2 vs original CMLM: **{gains['trained_no_graph_minus_cmlm_interface_pp']:+.3f} pp** interface (NOT an ESM2-only causal gain).",
 f"- V72 selective gated graph vs matched two-seed no-graph ensemble: **{gains['final_gated_minus_2_seed_no_graph_interface_pp']:+.3f} pp** interface.",
 "",
 "### Important distinctions",
 "",
 "- ESM2 alone here only sees an all-mask sequence of the correct binder LENGTH. It is unconditioned on antibody backbone or antigen; its weak score is not a fair structure-conditioned inverse-folding comparison.",
 "- CMLM-guided masked ESM2 sees only CMLM-predicted context and has each scored position individually masked in a fixed five-way partition; no true binder AA tokens enter either prediction.",
 "- The frozen 50/50 blend is NOT the same as the **trained** V65 no-graph structural-injection + correction model. A learned adapter can use ESM2 features in a qualitatively different way.",
 "- We did NOT evaluate a matched trained CMLM+correction with ESM2 disabled or an ESM2+correction without CMLM. Doing so fairly would require newly trained controls on FIT only.",
 "- Interface means 10Å CA contact subset; reported macro is mean of per-protein residue-accuracy. Multi-seed means and actual ensembles are different estimators; do not compare them as if identical fits.",
 "- The development VAL set has been revisited repeatedly; these are exploratory diagnostics rather than independent post-selection confirmation.",
 "- There is no measured binding affinity, RFdiffusion de novo generated-structure success or independent final publisher TEST accuracy.",
 "",
 "### Reproducibility",
 "",
 "Protocol docs/V74_VALIDATION_ONLY_COMPONENT_PROTOCOL_20261028.md, exact source scripts/v74_component_evaluator_20261028.py; machine-readable results, per-complex metrics and hashes under results/v74_20261028; historical model sources retained unchanged."
]
(out/"V74_FULL_COMPONENT_ACCURACY_REPORT.md").write_text("\n".join(lines)+"\n")
print("V74_ARCHIVED",len(rows),"methods",json.dumps(gains,indent=2))
