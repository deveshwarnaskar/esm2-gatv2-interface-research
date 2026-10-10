# Independent EnvZ qualification and architecture decision — 2026-10-10

**Result: NESTED_ADAPTIVE_WEIGHT_CONFIRMATION_ABORT. Predictive metrics/CIs: not computed. Architecture superiority: not tested. Operator novelty: not established.**

Own branch: `research/independent-envz-identifiability-audit-20261010`.
Pre-analysis freeze: `dc111dd3397bee6366b209f34ada2bbf147b4feb`.
Base runnable package: `10751f2e7ef9221c516029962d4b217b6f5f22bc`.
Concurrent V40 inspected: `a71a750d710790508e1f060a26e72b25554064c4`.
All remote branch heads were inspected before work, and inspected again before results. V41 remained at `bb94a9197875a9703d1a81f1e258a21df5e50070`; no new V41 result was available. V35's latest addition was a scoring workflow, not a result. No concurrent branch, PR #5/#6, historical gate or protected final holdout was changed.

## What the independent check resolves

Ghose et al. PNAS 2023, DOI https://doi.org/10.1073/pnas.2221163120, PMCID PMC10160972, measures one EnvZ mutant library in three actual regulator contexts: OmpR, RstA and CpxR. These are cellular signaling outputs, not purified equilibrium binder affinities or de-novo binder success measurements.

Author source: https://github.com/d-ghose/laub/tree/a78399cb50b44e9432c05757392d110845b579aa.
Author identity map: https://raw.githubusercontent.com/d-ghose/laub/a78399cb50b44e9432c05757392d110845b579aa/index_variant_pairs.csv.
Immutable Git blob: `7af83b1ff57f2bc02ff3b0786a0d84a706e00e8e`.
SHA256: `c4a0a747068b54fbc49a5b238bd6e7358ce246ec71f376d85807ee88b7b508cc`.

The table supplies 1201 distinct sequences: exactly 1140 canonical single substitutions, 60 stop substitutions and one wild type. The author fitting notebook writes the original `ind` into the named index field. Article Methods and supplement descriptions explicitly assign S7=OmpR, S8=RstA, S9=CpxR.

| Source | Rows | SHA256 |
|---|---:|---|
| S07/OmpR | 1182 | `6d445ffef97dbff762c16baa868a87073d1ce662a7df4682cf973f6b03a05412` |
| S08/RstA | 1201 | `60b9f66875a19323bad0d6191f141d4ccc05ecdc33e0af4032a2f12415796912` |
| S09/CpxR | 1201 | `26ce0e5451bc7456562f2bc58f4b7612aa1fbbe355ba0a0b9cf0edce459fc32f` |

All three individual files exactly match V40. OmpR has 19 missing original indices. Its unnamed pandas serialization column differs from the named index after deletions: joining by the unnamed column would misassign mutations. V40's apparent 1182-row intersection is therefore not itself a verified canonical mutation cohort.

Correct identity join yields **1121 common canonical single substitutions**, spanning 60 positions, with **48 complete 19-substitution positions** and 12 incomplete positions. Missing indices are preserved in the JSON. No score-based selection, imputation, mutation optimization or model fitting occurred.

Supplement endpoint: https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10160972/supplementaryFiles.
The downloaded ZIP SHA256 was `6d959dabba8004df15834df77bfcc21081ed7daf8af475b86a8807eaae82512a`, different from V40's `d8daf78ac4ce3b8d29654bfa53338034f3cf0b654dff348a6419f496ef28d45b`. The strict frozen archive check therefore **failed and aborted**. Exact assay-member matches are a separately labeled source diagnostic; they do not erase the failed container check. The cause of ZIP byte variation was not established.

## Mathematical stop rule before any prediction

For P true partners, outer leave-one-partner-out plus inner leave-one-training-partner-out leaves P-2 complete source landscapes.

For the raw SACT operator:
\[
d_s=|C|^{-1}\sum_{m\in C}(Y_{sm}-y_{hm})^2,\quad
w_s=\frac{\exp(-d_s/\tau-\beta D_{sh})}{\sum_t\exp(-d_t/\tau-\beta D_{th})},\quad
\widehat y_{hm}=\sum_s w_sY_{sm}.
\]

Here P=3, so the inner source count is one. Consequently w_1=1 and the prediction is Y_1 for **every** tau/beta. Calibration and sequence distance cannot identify the source-weight parameters; nearest, KNN and consensus coincide in this inner geometry. A deterministic first-grid-entry tie-break would produce parameters without validating them.

At least four genuine partners are necessary for two inner siblings; that count alone does not guarantee sufficient evidence. ON/OFF conditions are clustered observations within each molecular partner, not six independent partners. For ridge, some penalties can affect magnitude with one source, but this cannot identify relative source weighting or validate the SACT source-weight claim.

**Decision:** do not run or promote the requested nested adaptive-weight confirmation on this dataset. A separate future preregistration could freeze parameters from another family and test transport, using the verified assay member hashes. That is a different experiment; none was silently substituted here.

## Current architecture package and evidence

The reusable operator and SH3 reproducibility package are already present at `research/exact_sact_sh3_20261010/`, with API `src/interface_esm/sequence_anchored_transfer.py`. Inputs are complete experimental sibling profiles, target calibration indices/values and partner sequence distances. Outputs are assay-score predictions and normalized **sibling** weights.

| Existing gate | Paired primary gain, 95% partner/context bootstrap CI | Decision |
|---|---|---|
| JUN sequence term vs exactly matched raw calibration-only control | +0.018094 [0.012327, 0.024028]; 40/52 partners | Retrospective matched-control PASS |
| SH3 exact raw sequence term vs matched raw calibration-only control | -0.000962 [-0.004694, 0.001307] | Strict sequence-increment FAIL |
| SH3 raw SACT vs original strong simple selector | +0.003441 [-0.002632, 0.009092] | Strict superiority FAIL |
| Hsp90 ACST vs consensus | -0.006854 [-0.016793, 0.002441] | Strict FAIL |
| Hsp90 ACST vs SVD completion | -0.002272 [-0.008556, 0.001833] | Distinction FAIL |
| EnvZ nested weight confirmation | Not computed | ABORT before scoring |

The JUN result is positive evidence in that measured interaction regime. The retrospective diagnostic does not become fresh blinded confirmation. The SH3 source-identical metadata replication remains separately BLOCKED; the completed mathematical stress test uses independently pinned physical sequences. KRAS and every prior negative result remain preserved.

## Collision/claim boundary

| Mechanism | Closest collision | Distinction retained? |
|---|---|---|
| Nearest/KNN source landscapes | Memory-based/user-based collaborative filtering | No new operator |
| Calibration-distance softmax average | Distance-kernel/Nadaraya–Watson neighborhood CF | No new operator |
| Source-landscape ridge | Regularized linear stacking | No new operator |
| Full-span SVD fold-in | Orthogonal reparameterization of source ridge | Algebraically equivalent; prior max error 5.329e-15 |
| Sequence-prior source weighting | Content-based/kernel source similarity | Specific JUN empirical effect retained; novelty not established |
| Sparse measured mutation effects predicting unmeasured effects | Pro-Maya 2011; other few-shot DMS methods | Broad territory occupied |
| Same-protein, held-out-partner calibration protocol | JUN shared/specific biological effects, multi-assay methods, V29 audit | Potential benchmark contribution, not proven worldwide novelty |

Authoritative V29 mechanism resolution: `6ab369e1dd5c745982dd5fdb2a5a1a6dbfcf17aa:docs/V29_ACST_EXACT_MECHANISM_NOVELTY_AUDIT_20261010.md`. ACST is standard neighborhood/regression transfer in this geometry. No new exact-mechanism novelty search or neural architecture was claimed in this source audit.

A strictly increasing calibration transform cannot improve Spearman or top-k rankings of a fixed predictor; those are invariant absent ties/numerical artifacts. A rank-preserving calibration study can address magnitude calibration under a separately frozen magnitude endpoint. It cannot by itself rescue a failed rank-superiority gate. This is a mathematical observation, not an assessment of unpublished V41 implementation/results.

## Recommendation and remaining work

Use the existing package as an auditable research baseline and preserve the JUN positive with its narrow scope. **Do not label it a completed novel de-novo binder architecture.** A runnable implementation is available now; the requested stronger scientific claim is not established.

The next qualifying computational experiment should test one unchanged operator under a preregistered access regime on a clean new family with enough actual partners, or use parameters frozen entirely outside that family. No new model/version should be promoted merely by retuning the already scored families. Any change to normalized 20-amino-acid design probabilities needs a defined WT anchor/score meaning and a direct held-out design endpoint; a softmax over assay scores is generic energy guidance and does not supply novelty or experimental success. Actual de-novo success still requires prospective experimental measurements.

No finite computation-only deadline guarantees discovery of a novel successful architecture. The completed negative gates are the decision, rather than a reason to keep tuning until a positive appears.

## Verification

Focused identity/operator tests: **24 passed**. Full repository suite: **260 passed, 3 existing opt-in skips**. Added tests verify named-index joins, reject duplicate/missing keys, and check the literal implemented one-sibling tau/beta degeneracy versus a two-sibling counterexample. CPU torch 2.5.1, numpy 2.3.5 and pytest 9.1.1 were used. No pretrained checkpoint or protected holdout was opened. The strict source runner's archive failure is preserved explicitly; metadata diagnostics are not described as a protocol pass.

## Concurrent V43 checkpoint observed during final verification

V43 appeared at `815d668dc0a0faaf13e1a6712bfb385733b82ae7`. Its frozen protocol and corrected headerless-map parser were read without modification. The branch contained implementation, tests and a focused-test failure log; no scored architecture or final qualification JSON was present in the inspected tree. Its full-panel rule requires all 1140 missense identities in every assay. Our independently verified source counts imply that rule cannot pass on the current OmpR file: 19 canonical identities are missing and the common cohort is 1121. This is a source-count implication, not a claim that V43's workflow has completed. Both efforts now have the same pinned author map; our additional nested-weight degeneracy remains relevant to any later prediction protocol.
