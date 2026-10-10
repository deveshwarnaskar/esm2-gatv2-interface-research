# V19 experimental-residual successor — exact-mechanism prior-art audit — 2026-10-10

**Status: NARROW NOVELTY CANDIDATE ONLY. No historical novelty claim. Protected validation/final holdout and V8 confirmation remain sealed.**

## What is already occupied prior art

The following ingredients cannot be claimed as novelty:

1. **Experimental residual correction of a physics/predictor baseline.** Barnes et al., *Leveraging Neural Networks to Correct FoldX Free Energy Estimates* (ACS Omega 2026, DOI `10.1021/acsomega.6c01409`) trains a neural residual on experiment-minus-FoldX prediction. Therefore `D_exp - D_base` by itself is not novel.
2. **Interface-aware residual correction of mutation affinity predictors.** CIR-DDG (arXiv `2608.27530`) adds a learned residual adapter to fixed mutation-affinity predictors using cross-chain geometry. Therefore a target/interface-dependent residual adapter by itself is not novel.
3. **Target-/complex-aware inverse folding and inverse-folding-guided functional mutation design** are established. Complex inverse folding has been experimentally used for antibody evolution and target-conditioned inverse-folding families already exist.
4. **Property/preference alignment of inverse-folding models** is occupied by methods such as ProtAlign / MoMPNN (arXiv `2603.06748`). Generic preference or property corrections to ProteinMPNN are not novelty.
5. **Counterfactual protein optimization** and generic same-input/different-condition contrasts are broad prior art concepts. The word `counterfactual` is not a novelty claim.

## Narrow conjunction not located in the bounded audit

The bounded 2026-10-10 search did not locate an inspected protein sequence-design method that jointly does all of the following:

- starts from a normalized 20-amino-acid inverse-folding distribution;
- uses a frozen target-aware baseline predictor;
- learns the **target-differential prediction error** from the same mutation measured across different partners/targets;
- constrains the learned correction as a target-centered per-position 20-aa energy field;
- inserts that correction directly into the same normalized amino-acid distribution used to generate sequence;
- forbids a separate discriminator/classifier from carrying the specificity signal.

This absence is **not proof of worldwide novelty**. It defines the only defensible novelty boundary for the current candidate.

## Current candidate

`P_i(a|B,T) = softmax_a[log P0_i(a|B) + alpha*S_i(a|B,T) + beta*R_i(a|B,T)]`

with target-centered `R`, and paired residual supervision based on

`(D_exp(T1)-D_base(T1)) - (D_exp(T2)-D_base(T2))`.

The contribution cannot be described as `residual learning`, `target-aware inverse folding`, or `experimental correction`. The possible contribution is only the exact coupling of **cross-target experimental prediction-error supervision to a target-centered normalized design energy**.

## Decision

Proceed to one prospective development gate on the bZIP54 family-wide mutation data because the exact conjunction has not yet collided in the bounded audit. If the gate fails, preserve the failure; do not tune the same split. If it passes, perform a deeper full-text/code patent-style collision audit before using the word `novel` in a paper.
