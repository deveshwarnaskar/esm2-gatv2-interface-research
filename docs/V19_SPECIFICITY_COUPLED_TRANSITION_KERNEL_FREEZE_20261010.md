# V19 reference-conditioned specificity-coupled transition kernel — freeze — 2026-10-10

**Status: FROZEN BEFORE FIT. Novelty claim: NONE. Protected project validation/final holdout and V8 confirmation remain SEALED.**

## Evidence forcing this pivot

The Hodge-projected transition experiment produced a sharp result. Its raw target-conditioned 20x20 mutation field reached bait-macro target-profile Spearman **0.215340**, exceeding the scalar mutation scorer B (**0.203911**) and direct V19 state potential C (**0.182162**). But projecting that same field to one integrable 20-state potential reduced the signal to **0.163661**.

The next architecture therefore preserves the experimentally supported **reference-conditioned transition signal** rather than projecting it away.

## Two-pass sequence architecture

For a fixed binder backbone `B`, first obtain a structurally compatible draft sequence `A0` from the frozen binder-only structural prior `P0` (official ProteinMPNN in the eventual architecture).

At design position `i`, let the current/reference residue be `w=A0_i`. A target-conditioned network emits transition corrections for all 20 candidate residues:

`F_i(w,a | B,T)` for `a in {20 amino acids}`.

The one-pass refinement kernel is

`K_i(a | w,B,T) = P0_i(a|B) * exp(F_i(w,a|B,T)) / Z_i(w,B,T)`

with

`Z_i = sum_b P0_i(b|B) * exp(F_i(w,b|B,T))`.

The core experiment uses **one refinement pass only** from the frozen draft. It does not iterate the non-integrable kernel through newly generated residues, avoiding an unvalidated path-dependence claim.

## Specificity coupling with no auxiliary classifier

For an experimentally observed mutation `w -> m`, define

`R_i(w,m,T) = log K_i(m|w,B,T) - log P0_i(m|B)`

`= F_i(w,m|B,T) - log Z_i(w,B,T)`.

Target-choice supervision is computed directly from `R` across legitimate measured target alternatives. The same normalized candidate distribution used for sequence refinement must therefore identify the correct target context.

Anti-shortcut properties:

1. adding any candidate-independent target scalar `c(T)` to the whole row `F_i(w,·,T)` cancels exactly from `K` and `R`;
2. if the transition corrections are target-invariant, target-choice scores are identical across targets;
3. there is no auxiliary target classifier whose success can leave the mutation policy target-blind;
4. unlike direct V19 state energies, `F(w,a,T)` may depend on the reference amino acid `w`, preserving the pair-specific transition signal supported by the preceding gate.

## Development realization without a structural prior

The bZIP54 development source does not provide the eventual fixed-backbone ProteinMPNN prior. The gate therefore tests the **target-dependent correction kernel** with a uniform candidate prior, so

`Q_i(a|w,T) = softmax_a F_i(w,a,T)`

and

`R_i(w,m,T) = log Q_i(m|w,T)`.

This isolates whether the learned target correction itself is useful. It is not a claim about the full future `P0 + F` design distribution.

## Frozen transition-field network

Use the same 7,840-parameter field parameterization that produced the positive raw-transition result:

`z=tanh(W1 x+b1)`, hidden width 16;

`F=reshape(W2 z+b2,20,20)`.

For each measured mutation only row `w` is the refinement policy. No Hodge projection is applied.

## Frozen objectives

For each exact mutation panel measured across all 54 targets:

- centered quantitative MSE is applied to the raw selected transition score `F_wm(T)`;
- target-choice cross-entropy is applied to the **candidate-normalized** evidence `R=logsoftmax_a(F_w,a(T))[m]`, divided by `log(54)`.

A raw-score control uses identical architecture/optimization but target-choice CE on unnormalized `F_wm(T)`. A target-independent kernel control zeros the partner representation and uses the normalized objective.

## Prospective candidate-amino-acid endpoint

On each held-out bait, group mutations by `(position, wild-type residue, target)`. For groups with at least **10** measured canonical candidate mutant amino acids (count-only eligibility), compute Spearman correlation across candidate mutants between predicted `F_wm` and measured `dLFC`. Average candidate correlations within bait, then macro-average equally across baits.

This endpoint has not been inspected before this freeze.

Also retain the existing target-profile endpoint: for every fixed mutation, Spearman across 54 targets using normalized evidence `R`, averaged mutation -> bait -> macro.

## Frozen split/optimization

Use the same 4,717 complete bZIP54 mutation panels, frozen ESM2-8M representation, six whole-bait held-out folds, seed `20261010`, Adam lr `1e-3`, weight decay `1e-4`, 8 epochs, panel batch 64, no early stopping or hyperparameter search.

## Advancement rule

Advance this transition-kernel architecture only if all are true:

1. normalized-kernel target-profile Spearman is within **0.02** of accepted scalar B (`0.20391127667519063`);
2. normalized-kernel target-profile Spearman exceeds the target-independent kernel by at least **+0.05**, with paired bait-bootstrap lower bound above zero;
3. candidate-amino-acid macro Spearman exceeds the target-independent kernel by at least **+0.02**, with paired bait-bootstrap lower bound above zero;
4. candidate-amino-acid Spearman is higher for the normalized specificity-coupled kernel than for the otherwise identical raw-score control;
5. normalized kernel beats the target-independent kernel on candidate-AA Spearman in at least **70%** of held-out baits;
6. centered-profile RMSE of raw selected transition scores is no worse than accepted scalar B `0.8038595958667643`;
7. numerical invariance test confirms that arbitrary per-target row constants leave `R` unchanged to tolerance `1e-6`.

Do not modify thresholds after fitting.

## Prior-art boundary

Generic mutation matrices, iterative directed evolution, current-residue-conditioned mutation proposals, ProteinMPNN refinement, target-conditioned inverse folding, mutation-effect prediction, affinity guidance, and multi-objective sequence optimization are all prior art. The bounded search performed before this freeze also found iterative mutation operators and evolutionary transition matrices.

The only potentially novel exact conjunction is narrower: **a structurally anchored reference-conditioned 20-AA mutation kernel whose normalized candidate probabilities are reused as an exact likelihood-ratio target-specificity signal, trained from repeated multi-target experimental mutation measurements, with no auxiliary specificity head**. No inspected exact match was located in the bounded search. This remains an unproven novelty candidate until a deeper full-text/code/patent audit and independent-family evidence are completed.
