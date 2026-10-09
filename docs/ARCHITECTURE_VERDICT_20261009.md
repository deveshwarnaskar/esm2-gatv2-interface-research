# Architecture verdict — 2026-10-09

No validated novel successor is finalized. The implemented frozen ESM-2 plus ordinary GATv2 adapter remains the reference architecture. No large generation-quality or docking benefit has been demonstrated by the audited successor work.

## Fresh source checkpoints

- V14 triadic: `bd8f0d08789060b48761fa4f5b0d0df05682c09a`. A separately frozen paired-training follow-up also failed the utility-gain gate; the route is terminated as leading candidate. Its first negative result remains binding. The separate local-swap V14 route is unchanged at `8a44de502119654b30028454c8ee7cdb70938169`, with no saved performance outcome at that inspected head.
- V15: `539ffbc21ae2d30a717ebad1440625698b628ed1`. Rejected before fit for the exact two-edge routing collapse.
- V16: `3c117c4da24ca4f34ea23aac36ea4e96c627f204`. Downscoped after a reported close architectural precedent. This audit records that source decision; it does not independently certify the entire ConTact comparison.
- V17: `2d50fe4b99b4a25635f8d4eebf5b3b4a60279282`. Concurrent rejection for linear aggregation collapse. The earlier ten synthetic sanity checks do not refute this additional identity.

## Independent V17 operator verdict

All calculations below use anonymous finite arrays, with no domain fitting or predictions. Let U be an M by M vector-valued array. Summing the pair contrasts over unordered pairs counts every diagonal entry M-1 times and every off-diagonal entry once with a negative sign:

`sum_{j<k}(Ujj+Ukk-Ujk-Ukj) = M * sum_j Ujj - sum_{j,k} Ujk`.

Dividing by M(M-1)/2 gives:

`mean_pair_contrast = 2M/(M-1) * (mean_diagonal(U) - grand_mean(U))`.

For row/column double-centered C, `mean_diagonal(C) = mean_diagonal(U) - grand_mean(U)`. This is a channelwise identity, including vector-valued representations. Thus linear averaging does not preserve separate pair contrasts. On the centered matrix space, each channel has readout rank one and kernel dimension `(M-1)^2-1` for M>=2.

A nonzero centered 3 by 3 witness has rows `[1,0,-1]`, `[0,-1,1]`, `[-1,1,0]`. Its three pair contrasts are `[0,3,-3]`, while their mean is zero. Strong opposing pair contrasts can disappear completely at the proposed aggregation.

The independent verifier covers five seeds, M=2 through 10 and widths 1,3,11: 135 cases. It checks the identity, joint relabeling, additive cancellation and antisymmetric invisibility, plus the exact information-loss witness. See the saved result for numerical errors. A deterministic repeat must match before checkpointing.

This establishes equivalence of the proposed readout to a scaled centered-diagonal statistic on the SAME tensor. It does not establish equality of complete V12 and V17 models: activations, projections, weight sharing, base paths, training and the M-dependent scale can differ. A fixed gate cannot universally absorb a scale that varies across neighborhood sizes. Those qualifications do not make this linear pooling a newly distinct operator.

## Historical originality and practical usefulness

Functional ANOVA and interaction purification are established mathematics: Lengerich et al., AISTATS 2020, https://proceedings.mlr.press/v108/lengerich20a.html. Mixed coordinate-swap differences are also explicitly present in Di Cecco, 2026, https://arxiv.org/abs/2607.20201. These sources occupy generic operator ideas, not every possible complete domain architecture. Failure to find an identical complete system is not proof of historical originality.

Do not fit or promote V17 as the leading novelty candidate. Preserve its specification and negative mathematical result. A concrete baseline exists; no new architecture is cleared for a novelty claim. The next work is a mechanism comparison with a demonstrable distinction, not a deadline-based novelty declaration.

No protected holdout, V8 confirmation, new domain training, sequences or poses were accessed or produced by this audit. PR #5/#6 and concurrent branches must remain unchanged. Boltz or additional compute cannot fix this mathematical identity or prove historical novelty.

## Independent V18 continuation

V18 is implemented but its concurrent one-epoch paired smoke at `244683872160be0e328dfd407ef33fe927b6c26c` fails advancement. Independent exact-hash arithmetic reproduces all five saved evaluation aggregates and paired point estimates. Utility gain `1.338063454141423e-7` is below both preserved freeze thresholds (0.0005 and 0.005). Actual V18 NLL is slightly worse than the frozen base; top-1 is unchanged and top-5 is below the base.

An independent 135-case/nine-rank audit verifies a genuine nonlinear-readout distinction from V17, including a production-form SiLU witness, and qualifies remaining information-loss limits. Generic shared nonlinear set encoding and k-order invariant pooling have established Deep Sets/Janossy precedents; exact full-composition originality remains unproved. The intact ordinary GATv2 reference is retained. No novel and successful successor has been finalized.

Read `docs/V18_INDEPENDENT_MECHANISM_AND_RESULT_VERDICT_20261009.md` and `docs/CHAT_HANDOFF_V18_INDEPENDENT_AUDIT_20261009.md`. The conflicting pre-outcome freeze files are preserved; no result or rule was changed, no new fit was run, and the original protected data were not accessed. Do not rerun completed V18 or retrospectively tune its recipe to obtain a pass.

## Fresh V19 objective audit

Concurrent V19 at `72d5b747c14ad76b5b797d7de6b82df5e715f74a` is a specified prior/energy conditional model with tied context-choice training; no saved V19 trained result exists at that inspected head. Independent 135-case checks verify that the common reference ratio subtraction cancels from context choice and its gradients. The source's six sanity checks reproduce.

Primary AAAI 2006 multi-conditional learning already combines generation and classification likelihoods with shared parameters. Reject that generic objective as an architectural invention; exact full domain composition remains unproved. Anonymous counterexamples qualify nuisance shortcuts and exact-joint versus pseudo-likelihood semantics. Read `docs/V19_INDEPENDENT_LIKELIHOOD_VERDICT_20261009.md` before fitting. The legitimate alternative-context data gate remains unresolved; V18's negative screen is not a causal diagnosis of its failure. No new fit or protected-data access occurred.
