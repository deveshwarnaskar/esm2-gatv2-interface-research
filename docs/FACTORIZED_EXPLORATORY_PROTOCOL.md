# Factorized successor: exploratory study protocol

Status: design specification, **not** a registered confirmatory test or a successful model.

## Separation of evidence

The completed Gate C archive and its 58-example validation split diagnosed the earlier architecture. Do not reuse that split as a fresh, untouched confirmation set. Keep the 58-example final holdout sealed through architecture selection, hyperparameter tuning, and the present exploratory work.

Derive an inner family-separated development split only from the 292 original training examples, grouping by the manifest's diagnostic component and any shared target/homology group. Save membership, data hashes and leakage audit before any runs. If too few independent groups remain for stable inference, obtain additional independently curated complexes rather than weaken the split. Use the original 58 validation examples at most once after a candidate and analysis are frozen, explicitly identifying their prior exposure; a genuinely independent external set is required for strong confirmation.

## Predeclared exploratory comparisons

Use the same frozen pretrained ESM-2 weights, native masked token head, masking and evaluator, data membership, training budget, seeds, and graph construction for each arm:

| Arm | Target hidden states | Cross-pose edges | Binder intrachain graph |
|---|---|---|---|
| ESM-2 | none | none | none |
| Sequence | pooled target states | none | none |
| Pose | zeroed target states | native pose | none |
| Intra | none | none | native fold |
| Joint | pooled target states | native pose | native fold |
| Pose control | zeroed target states | degree/distance-matched wrong pose | none |

The sequence-only and pose-only channels have different parameter counts and conditioning information; report counts and include matched-capacity controls before attributing a difference to information source. Generate wrong-pose controls within training folds, preserve graph density and observed-mask eligibility, and never import native binder labels into any feature. Do not claim rotation or translation invariance until coordinate perturbation tests cover the graph builder, including local frames.

Primary exploratory outcome: family-macro canonical-20 masked NLL paired against ESM-2; also report per-family deltas, 95% family-block bootstrap intervals and worst-family harm. The specific family-bootstrap gate and threshold for a later confirmatory study must be frozen *before* that independent data are evaluated. Ablate target-sequence swap, pose swap and edge-feature shuffle while holding the binder and residue mask fixed. A pose channel that does not beat the matched wrong-pose control across independent families fails the geometry-utility premise. Selection on a favorable mean alone is insufficient.

## Engineering and claim gates

1. Run complete software tests and official pretrained-weight integration on the candidate branch. Track code SHA, dependencies, graph/mask hashes and seed.
2. Materialize a train-derived split and controlled experiment runner; review leakage and pose-control validity before exploratory fitting.
3. Freeze a single candidate and a truly independent confirmation plan before making a strong geometry-utility claim.
4. Only if geometry utility survives should the paired G+/G− objective and an architecture-specific novelty claim be revisited. Compare exact closest mechanisms again at that point.
5. Keep the original final holdout untouched until every architecture, threshold and statistical analysis is fixed.

Gate C's failure is a valid result. This candidate is a hypothesis to test, not a replacement that is already demonstrated superior.


## Control validity and current execution status

The inner split implementation is `interface_esm.data.development`. It reads the
content-checked frozen manifest, discards every original validation and test
record, joins original training records through diagnostic component, homology,
official cluster, PDB, source hash and exact sequence, then writes a deterministic
train/development manifest plus ID audit. This split is exploratory; its
development families are drawn from the same original training cohort.

A source-index permutation alone is **not** a meaningful wrong-pose control for
the present pose branch. That branch zeroes all target hidden states; with the
same receiving binder indices and edge-feature multisets, its attention and
aggregation are invariant to merely relabeling source endpoints. The synthetic
test documents this null comparison. A real negative control must reassign the
geometry received at binder positions while matching graph density and distance
distribution and preserving observed masks; it must be generated within each
training fold, independently of labels, and audited for retained interface
eligibility and accidental native-pose recovery. Feature permutation is a
separate graph-feature-shuffle ablation, not proof of a realizable wrong pose.

No pose-versus-wrong-pose performance conclusion is permitted until that control,
the common training runner, and matching audit are implemented. The sealed
original test is outside both the inner split and these exploratory comparisons.


## Rigid-pose feasibility checkpoint, 29 September 2026

The first physical control rotates and translates the complete observed target
backbone as a rigid body, then rebuilds cross edges and optional local-frame
features from coordinates. It never uses native binder labels or scores to choose
a transform. Its default matching rule requires the exact edge count and exact
per-receiver degree vector, maximum sorted RBF-derived distance difference 1 A,
and a changed feature multiset at a receiving binder residue. Contact topology
may remain identical because the geometry features still change. It fails
explicitly when no candidate passes.

Hosted [run 36609071143](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/36609071143)
passed 65 software tests with three optional skips, rebuilt the audited
228/64 inner manifest (SHA256
`1a12e6af4d1fb16ecafbb7d306f8baea51a8bcea1ce1e4eabb0c6c956bf6f0ae`),
and tried 64 deterministic rigid motions per complex. **No complexes matched:
228/228 training and 64/64 development failed.** The complete per-ID failure
audit is in the `train-derived-development` artifact of that run.

This is a negative *control-feasibility* result, not a model-performance result.
The proposed preregistered equal-budget comparison cannot be run with this
control: there is no paired training/development population. Do not silently
replace it with source-index permutation (an exact null for the pose branch),
feature shuffle (a distinct ablation), or unmatched random poses. A revised
control search or matching tolerance is a new, explicitly amended exploratory
protocol. Audit coverage, geometry change, distance/degree balance, and
representation of development families before fitting any model. The original
58 validation and 58 final-test complexes remain outside this work.


## Explicit amendment V2: label-blind feasibility search

The strict V1 audit above is preserved. The amended V2 control is exploratory and
was specified after observing V1's zero coverage, before any successor model
NLL was computed. V2 rigidly rotates the *entire target backbone* about the
native contacting target CA centroid by a seeded 20–70 degree rotation and
applies a seeded translation of up to 1.5 A. It rebuilds the 8 A cross graph
and, where requested, N/CA/C frame features. Within 256 candidates per complex,
take the first satisfying all of these fixed conditions:

- RMSD of the native contacting target CA positions after the rigid motion at
  least 2.5 A; target and binder CA observation masks stay unchanged.
- Absolute total edge-count difference at most 20% of native.
- Mean absolute receiver-degree difference at most 1 edge per binder residue.
- Maximum difference across eleven 0–100% quantiles of RBF-derived cross-edge
  distances at most 1.5 A.
- The per-binder sum of the first 16 distance-RBF features changes, so the
  zero-target-state pose branch can in principle distinguish native from decoy.

No binder amino-acid identity, masked label, training loss, or development score
selects a motion. Both failures and attained balance values must be archived.
Coverage and family counts must be reviewed before fitting. If no usable common
paired cohort results, report that negative feasibility result. Any subsequent
change to these rules requires another explicit amendment and new feasibility
audit, and cannot be described as the original preregistered comparison.


## Explicit amendment V3: interface receiver balance

Hosted [V2 run 36610118998](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/36610118998)
passed 67 tests (three optional skips) and found V2 matches for 223/228
training and 61/64 development complexes. Among matched development complexes,
median edge-count fractional error was 0.106, median all-binder receiver-degree
error 0.327, median distance-quantile error 0.859 A, and median target-interface
RMSD 4.25 A. Eight per-ID failures and every match are archived in that run.
These are feasibility metrics, not model outcomes.

Inspection identified that averaging degree error over *all* binder residues
can hide large changes at the native interface. Before fitting any model, V3
retains V2's rigid-motion search, seed, 256-attempt budget, 2.5 A minimum
interface displacement, 20% edge-count bound and 1.5 A distance-quantile bound,
but additionally requires the wrong pose to preserve exactly which binder
residues receive any cross edge. Its mean absolute degree error at these
native interface receiving residues must be at most 1.0 edge. V3 records that
receiver count and the achieved balance. The original native 8 A mask is never
computed from the decoy. V2 and its archived audit remain unchanged.

V3 is a second exploratory feasibility amendment prompted by a discovered
control defect, not a preregistered confirmatory comparison. Check coverage and
family representation before using a common paired subset. If the retained
cohort is too small or biased, report failure and obtain independent structures.

Before reviewing V3 coverage, require at least 200 matched training complexes,
50 matched development complexes and 25 distinct development diagnostic
components for exploratory model fitting. Use the same matched subset for every
arm; report its relation to the full 228/64 split, every excluded complex and
the family-level balance. These thresholds are engineering feasibility gates,
not a confirmatory statistical power calculation. If any fail, stop the model
comparison instead of weakening them after viewing outcomes.


## Explicit amendment V4: bounded tangential rigid slide

Hosted [V3 run 36610666814](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/36610666814)
passed 68 software tests with three optional skips, but retained only **25/228
training and 11/64 development** complexes. The prespecified 200/50/25
feasibility gate failed; V3 model fitting did not begin.

Before any successor model fit, V4 changes the geometry-only proposal: instead
of sampling arbitrary 20–70 degree target rotations, derive two tangents from
the native contacting binder CA patch and rigidly slide the whole target in
that plane by 2.5, 2.75, 3.0 or 3.5 A with bounded 0/±5/±10 degree rotations
about the normal. The deterministic phase/angle schedule tries 256 motions.
No native amino-acid label or model score enters this search. V4 retains V3's
exact receiver-contact mask, at least 2.5 A target-interface RMSD, at most 20%
edge-count error, at most 1.0 mean degree error on native receiving interface
residues, at most 1.5 A maximum distance-quantile error, and a demonstrable
change in the pose branch's receiver feature sums. The 200 training / 50
development / 25 development-component feasibility gate remains unchanged.
Archive failures and per-example balance. This is a new exploratory feasibility
amendment, not a successful preregistered control or independent confirmation.


## V4 feasibility result and bounded partial study

Hosted [run 36611262549](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/36611262549)
passed **69 tests with 3 optional skips**. Its deterministic, label-blind V4
audit retained only **63/228 inner training** and **17/64 development**
complexes. The 200/50/25 gate failed, so no common V4 paired cohort and no
native-versus-wrong-pose model comparison exist.

Stop serial decoy-rule search on this same cohort. A stronger future control
needs independently provided alternative physical poses or a separately
developed docking/decoy dataset with a frozen matching method, followed by
independent family-level testing. Keep V1–V4 negative feasibility evidence.

A bounded partial exploratory study may fit sequence-only, pose-only,
intra-only and joint adapters against the same frozen ESM-2 baseline on the
full 228/64 train-derived split, using seeds 7/17/27, five epochs, CA 8 A
graphs, after layer 3, hidden width 64, AdamW learning rate 0.001, batch 4,
mask seed 49317 and the existing canonical-20 family-macro evaluator.
All trainable arms get the same epochs and optimizer budget. Record parameter
counts, per-family deltas and family-block intervals. This study is incomplete
with respect to the originally planned matched wrong-pose and capacity controls;
a favorable pose result cannot establish physical pose utility or novelty.
The original 58 validation and 58 final-test records remain excluded.

For a capacity check, additionally fit sequence-only at hidden width 239 and
pose-only and intra-only at hidden width 175. Their approximate trainable
parameter counts are respectively 229,441 and 229,776, versus 229,507 for
joint at width 64 (ESM width 320; verified counts must be taken from each
run). Use the same 3 seeds and five epochs. The wider single-channel arms
check whether the joint arm benefits merely from greater trainable capacity.
A pose-only mean-aggregation arm at width 64 is a separate operator control.
These controls still cannot replace the missing physical wrong-pose comparison.


## Completed bounded partial matrix, 30 September 2026

The [complete 24-run archive](../results/successor_factorized_20260930_1a12e6af/README.md) contains each per-seed result, the provenance/checksum index, full per-family summary, and direct paired comparisons. All eight arms × seeds 7/17/27 completed on the registered 228/64 training-derived split, with the original validation and final holdout unscored. The aggregate run validated example IDs/families/masks, allowing at most 1e-5 independent-host ESM baseline NLL drift (observed maximum 2.15e-6). Joint is statistically unresolved against the capacity-matched sequence and intrachain controls. The pose branch lacks a physically matched wrong-pose comparison. The next adaptive, not independently confirmatory, target-sequence plus binder-fold ablation is frozen in [FOLD_SEQUENCE_PROTOCOL.md](FOLD_SEQUENCE_PROTOCOL.md) after the [exact-mechanism audit](EXACT_MECHANISM_PRIOR_ART_20260930.md).
