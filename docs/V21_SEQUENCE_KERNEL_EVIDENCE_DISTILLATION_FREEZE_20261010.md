# V21 Sequence-Kernel Evidence Distillation (SKED) — frozen protocol — 2026-10-10

**Status: FROZEN BEFORE ANY V21 OUTER SCORE IS READ.**

V20 is preserved as the positive cross-partner consensus checkpoint. V19 remains a negative checkpoint. PR #5, PR #6, V8 confirmation, all prior negative results, and the protected original final holdout remain untouched and sealed.

## Goal

Performance first. Overlap with BA-DDG, StaB-ddG, ProteinGuide, empirical Bayes, kernel transfer, or related prior art is allowed. No novelty claim is attached to this gate.

V20 showed that mutation effects measured against sibling SH3 partners transfer extremely strongly to an unseen partner, but its selector chose plain partner consensus in every fold. V21 asks whether **target-sequence similarity can distill that experimental teacher into a target-aware 20-AA design score that is at least as strong as consensus and ideally strictly stronger**.

## Frozen cohort and outer split

Use exactly the V20/V19 common-complete MYO3/Myo3 SH3 cohort:

- 58 sites
- 8 partners: Aim21, Arc18, Bbc1, Bzz1, Lsb3, Osh2, Pan1, Srv2
- 19 measured non-WT canonical substitutions per site-partner panel
- 8,816 measurements
- the same four held-out-partner outer folds
- the same official ProteinMPNN P0 prior and hashes
- source dF semantics unchanged

For each outer fold, the two test partners are completely excluded from expert/hyperparameter selection. Only the six training partners may supply experimental mutation measurements.

## Frozen target representation

Use frozen ESM-2 `esm2_t6_8M_UR50D`, layer 6. Each full partner sequence is embedded in deterministic non-overlapping 900-residue chunks exactly as in V19 and residue-count-weighted to one 320-dimensional vector. L2-normalize these target vectors; cosine similarity is the target kernel. No assay outcomes enter target representation.

## V21 score

For an unseen target T*, source partners t in the current training set, site i and candidate amino acid a:

1. Compute cosine similarities `s(T*,t)` from frozen target embeddings.
2. Keep the top-k source partners by similarity.
3. Compute weights `w_t proportional exp(tau * s(T*,t))` over those sources.
4. Form a target-aware experimental teacher score `E_i(a|T*) = sum_t w_t * dF_i(a,t)`.
5. Within each 19-AA non-WT panel, standardize E and frozen ProteinMPNN log P0.
6. Candidate score is `S_i(a|T*) = z(E_i(a|T*)) + beta * z(log P0_i(a))`.
7. For a normalized 20-AA design distribution, set the WT reference score to 0, insert the 19 candidate scores, and apply softmax. Ranking evaluation uses the same 19 measured non-WT candidates as V20.

## Frozen candidate grid

- `k in {1,2,3,6}`; when fewer sources are available in an inner fold, k is capped at the source count.
- `tau in {0.5, 2, 8, 32}`.
- `beta in {0, 0.25, 0.5, 1}`.
- explicit plain-consensus candidate equivalent to uniform weighting and `beta=0`.
- explicit frozen P0 baseline.

No grid expansion after outer results are read.

## Frozen model selection

Within each outer fold, choose exactly one V21 candidate by leave-one-training-partner-out inner validation among the six training partners. For each pseudo-held training partner, source measurements come only from the other five training partners. Select by mean panel Spearman across all inner pseudo-held panels. Deterministic tie-break order is the fixed candidate enumeration order in code.

## Metrics and baselines

Report panel-macro Spearman, top-1 best-AA recovery and top-3 recovery for:

- V21 SKED
- plain cross-partner consensus (the V20 winning expert)
- frozen ProteinMPNN P0

Use 20,000 target-stratified site bootstrap repeats with seed 20261010 for V21, V21-P0, and V21-consensus.

## Frozen decision tiers

**Strict upgrade:** all of the following:

1. V21 bootstrap lower bound > 0.
2. V21-P0 bootstrap lower bound > 0.
3. V21-consensus bootstrap lower bound > 0.
4. V21 beats consensus in per-target macro Spearman for at least 5 of 8 partners.
5. normalized-distribution invariants pass.
6. protected final holdout remains sealed.

**Useful survival but not strict upgrade:** criteria 1, 2, 5 and 6 pass, V21 is no worse than consensus by more than 0.01 macro Spearman, but strict criteria 3/4 fail.

Otherwise V21 fails this frozen gate. Do not retune on the same outer scores.

## Claim boundary

Even a strict pass would establish only a strong target-aware **cross-partner experimental-transfer** architecture on this SH3 family. It would not by itself prove superiority to BA-DDG/StaB-ddG/ProteinGuide on their benchmarks, worldwide novelty, or cold-start de-novo binder design.