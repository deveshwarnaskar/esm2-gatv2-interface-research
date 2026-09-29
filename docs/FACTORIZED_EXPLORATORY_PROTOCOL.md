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
