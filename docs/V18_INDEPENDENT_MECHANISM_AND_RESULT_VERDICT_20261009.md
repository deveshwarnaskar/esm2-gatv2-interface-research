# Independent V18 verdict, 2026-10-09

**No validated novel successor is finalized. V18 fails the saved development advancement rule. Historical originality remains unproved.**

Source branch: `research/v18-odd-swap-set-residual-20261009`. Production source inspected at `8cdaec7cce404e868428d58d46bb5802d0bddeef`; later freeze at `2cafb4d8c2610bf2541c06469341f3a495ea3f94`; concurrent negative result at `244683872160be0e328dfd407ef33fe927b6c26c`. Preserve these histories and all earlier negatives.

## Concrete architecture

Frozen ESM-2 representations enter an adapter after layer 3. The adapter retains an ordinary GATv2 path and adds a separately gated path. For each local neighborhood, the second path builds `U[j,k,h]=SiLU(q[h]+x[j,h]+y[k,h])`, forms `D[j,k]=U[j,j]+U[k,k]-U[j,k]-U[k,j]`, and computes `mean(tanh(W D[j,k]))` over unordered pairs. A linear output projection and scalar tanh gate add this to hidden states. Remaining ESM layers and the original prediction head then run.

This is a hidden-state adapter, not a docking-pose generator or a separately calibrated physical-quality model. ProteinMPNN is not part of this V18 implementation. The earlier prior-plus-correction proposal remains a different incomplete route.

## What is independently established

The source's seven anonymous sanity assertions reproduce, with only floating-point roundoff differences. A new audit passes 135 configurations and nine contrast-map rank checks, maximum numerical error `1.33e-15`; a repeat is byte-identical.

For the same pair tensor, nonlinear-before-pooling is not determined by V17's linear summary. Importantly, the new witness uses the production-form scalar channel `SiLU(q+x_j+y_k)`, not only arbitrary matrices: two query values give identical linear summaries and a nonlinear output gap `0.3613573845`. This establishes a surviving operator distinction, not trained advantage or historical priority.

The branch still has information loss. All odd encoders annihilate a token multiset `{v,-v,0}`, despite nonzero contrasts. Every contrast ignores skew-symmetric changes to U; a three-cycle has scores +3 and -3 while all pair-swap contrasts are zero. Mean pooling also cannot recover multiplicity from replicated token multisets. These arbitrary-array witnesses do not prove that the production encoder realizes each blind spot, or that the intact ordinary attention path loses that information. A zero correction does not certify absence of an interaction.

For one channel the contrast-map rank is `M(M-1)/2` and kernel dimension is `M^2-M(M-1)/2`. Independent off-diagonal coordinates give the rank directly. Joint relabeling, additive cancellation, transpose invariance, two-row sign reversal, and V17's linear identity were independently checked.

## Prior-work boundary

Deep Sets (Zaheer et al., NeurIPS 2017, Sections 2.2 and 3.1) already uses shared element transformations followed by invariant pooling. Janossy pooling (Murphy et al., ICLR 2019) explicitly studies invariant pooling of k-order interactions. V18 fits these generic families. This does not establish a previously identical complete domain architecture, but forbids claiming nonlinear pre-pooling or pairwise invariant pooling as the invention.

Sources: https://arxiv.org/html/1703.06114v3 and https://openreview.net/pdf?id=BJluy2RcFm . The Hugging Face Deep Sets page was inspected; its paper-search connector returned UNAVAILABLE. A separate Hugging Face metadata read verified access to the existing baseline model, not V18 performance. Search absence is not proof of worldwide originality. The two attached GATv2/ESM papers were inspected as baseline context, not evidence of V18 priority.

## Concurrent empirical result: independently verified negative

Pinned result: `results/v18_nested_paired_smoke_20261009_cd6a83b1/result.json` at `244683872160be0e328dfd407ef33fe927b6c26c`. Exact Git blob `23e02b3de8b19fa8820e68659583b8e79ef90325`; SHA256 `d9633480bf2cadf1827c6873dcde31234cc5ca14797ec246a7fa0f295de21a6c`.

All five saved evaluation aggregates were reconstructed from their rows: 58 examples and 49 stored family labels each. Per-family/micro/macro arithmetic, paired IDs/families/masks, all four paired summaries' point estimates, parameter counts, and the decision match. Bootstrap sampling, homology membership, training execution and split isolation were not independently rerun. No protected data or model predictions were accessed/generated in this audit.

| Quantity | Reconstructed value |
|---|---:|
| Frozen base actual NLL | 2.8895528794956857 |
| Linear-control actual NLL | 2.889571476955803 |
| V18 actual NLL | 2.8895713934282057 |
| V18 minus control actual NLL | -0.000000083527597283 |
| Control registration utility | 0.000003096197738128 |
| V18 registration utility | 0.000003230004083543 |
| Utility gain | 0.000000133806345414 |
| Required gain in executed freeze | 0.0005 |

The observed gain is about 3,737 times smaller than that threshold. The frozen decision is DO_NOT_ESCALATE. Top-1 is identical in all three actual arms. V18 and control have identical top-5, both slightly below the base. V18 actual NLL is slightly worse than the base (`+0.000018513932519948`). There is no demonstrated actual reconstruction improvement over the base here.

The saved individual actual-versus-roll intervals include zero, but their sampling was not independently reproduced in this runtime. They are family-resampling summaries from one development seed, not physical validation or training-seed uncertainty.

## Protocol qualifications

Two preserved pre-outcome files conflict: `V18_NESTED_PAIRED_SMOKE_FREEZE_20261009.md` and its runner require utility gain 0.0005; the later `V18_PAIRED_MECHANISM_SMOKE_FREEZE_20261009.md` and its separate runner require 0.005. The saved result uses the former. No inspected amendment resolves which executable is canonical. The result fails both thresholds, so this discrepancy cannot change its negative advancement decision. Do not delete either freeze or silently redefine its threshold.

The advancement gate also permits actual NLL degradation up to 0.02. An anonymous witness with control actual/roll losses 1.0/1.1 and candidate losses 1.01/1.116 passes even the stricter utility gate while worsening actual predictions. A gate pass would therefore not alone prove better reconstruction. The paired objective can improve separation by making the artificial rearrangement worse; that is part of its intended mechanism screen, not physical evidence.

The control omits tanh rather than moving tanh after pooling. It tests nonlinear token encoding against a linear collapsed path; parameter-count equality is not functional-capacity equality. A post-pooling nonlinear control could address a different attribution question, but was not frozen for this result and cannot retroactively rescue it.

## Decision and recovery

Do not promote V18 or repeat/tune its failed recipe to obtain a pass. The mathematical distinction survives; usefulness is unsupported by this screen; exact full-composition originality remains unproved. A one-epoch negative result also does not prove that every related mechanism can never work.

Before another candidate, state one independently motivated limitation of the reference method, one mechanism difference surviving prior-work/equivalence review, and an endpoint that actually observes the claimed improvement. Preserve the original final holdout, PR #5/#6, all negative results and concurrent branches. Do not substitute a new version number for that evidence.

Reproducers: `scripts/research_audit/audit_odd_set_limits.py` and `scripts/research_audit/verify_v18_smoke_arithmetic.py`; aggregate outputs under `results/v18_independent_audit_20261009/`. The raw result remains on the concurrent source branch. This audit has not trained a model; PyTorch is absent locally.
