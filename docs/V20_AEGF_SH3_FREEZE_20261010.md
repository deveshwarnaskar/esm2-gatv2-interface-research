# V20 performance-first evidence-gated fusion — frozen SH3 gate — 2026-10-10

**Status: FROZEN BEFORE ANY V20 OUTER-FOLD SCORE IS READ.**

This gate follows the failed V19 reference-conditioned kernel without retuning V19. PR #5, PR #6, V8 confirmation, all prior negative results, and the protected original final holdout remain untouched.

## Goal

The optimization priority is now performance-first: exact novelty is secondary to obtaining a demonstrably stronger architecture. Partial or substantial overlap with BA-DDG, StaB-ddG, ProteinGuide, or related guidance/fine-tuning methods is acceptable. The claim tested here is only **performance in the frozen SH3 cross-partner adaptation regime**, not worldwide novelty and not superiority to published methods that are not directly benchmarked here.

V19 taught a specific lesson: an unconstrained learned target residual can damage a strong frozen ProteinMPNN prior. V20 therefore uses a conservative evidence-fusion architecture that can preserve the structural prior unless cross-partner experimental evidence earns weight under inner validation.

## Scope / access regime

Same independent Dibyachintan et al. Myo3 complete-58 cohort already integrity-locked for V19:

- 58 sites
- 8 physical partner contexts: Aim21, Arc18, Bbc1, Bzz1, Lsb3, Osh2, Pan1, Srv2
- 19 non-WT canonical substitutions per site-partner panel
- 8,816 measurements
- same frozen official ProteinMPNN `P0`
- same four outer held-out-partner folds
- no protected final holdout

This is a **data-rich cross-partner adaptation** test. For a held-out partner, V20 may use mutation measurements from the same binder/sites against the six training partners, but never measurements from the held-out partner. A pass therefore does **not** establish cold-start de-novo binder design.

## Architecture: V20 Adaptive Evidence-Gated Fusion (AEGF)

For each outer fold and each site/candidate amino acid:

1. `P0(i,a)` is the frozen ProteinMPNN log-probability.
2. `C(i,a)` is the mean experimental `dF` for that exact mutation across the available training partners only.
3. `V(i,a)` is the across-training-partner variance for that mutation.
4. Within each 19-AA candidate panel, `P0` and `C` are separately z-scored.
5. A variance-reliability gate is `R(i,a) = 1 / (1 + V(i,a)/(median_a V(i,a) + 1e-8))`.
6. The fixed candidate expert family is:
   - `P0`: structural prior only
   - `CONSENSUS`: cross-partner consensus only
   - `UNGATED(beta) = z(P0) + beta*z(C)`
   - `VAR_GATED(beta) = z(P0) + beta*R*z(C)`
   with `beta in {0.25, 0.5, 1, 2, 4, 8}`.
7. **No outer-test information chooses the expert or beta.** Inside each outer fold, the expert/beta is selected by leave-one-training-partner-out inner validation over the six training partners, maximizing mean 19-AA panel Spearman across all inner held-out panels. Deterministic tie-break: P0 first, then smaller beta, then variance-gated before ungated, then consensus.
8. The selected expert is refit only by recomputing `C,V` from all six outer-training partners; there are no gradient-trained V20 parameters.

This is intentionally closer to empirical-Bayes/stacking/guidance families than V19. Its purpose is to answer the performance question quickly and cleanly.

## Frozen outer folds

- fold 0: test Aim21, Lsb3
- fold 1: test Arc18, Osh2
- fold 2: test Bbc1, Pan1
- fold 3: test Bzz1, Srv2

## Frozen metrics and decision

Primary metric: equal-panel macro Spearman over the 19 measured non-WT candidates.

Also report top-1 and top-3 best-substitution recovery and per-target Spearman.

Bootstrap: 20,000 repeats, seed 20261010, resample 58 sites within each of the 8 held-out targets and average targets equally.

V20 survives this performance-first gate only if all hold:

1. V20 absolute Spearman bootstrap lower bound > 0.
2. `V20 - P0` Spearman bootstrap lower bound > 0.
3. V20 beats P0 in per-target macro Spearman for at least 5/8 held-out partners.
4. V20 macro Spearman is no worse than cross-partner consensus by more than 0.01.
5. Frozen P0 reproduction matches the V19 complete-58 baseline (`0.3478372655777374`) to numerical precision.
6. No protected holdout is opened.

No threshold, beta grid, expert family, folds, cohort, or pass rule may be changed after outer-fold V20 scores are read. A failure is preserved as a negative result.
