# Independent algebra audit of the experimental-residual target-switch candidate — 2026-10-10

Pinned concurrent freeze: eebe301a321837341f94afd9d2a09e5d3203d4f6, docs/EXPERIMENTAL_RESIDUAL_TARGET_SWITCH_ARCHITECTURE_FREEZE_20261010.md. This independent audit does not modify that branch or stop another model's task. Biological novelty/utility remains unproven.

## Exact change of variables

Let D_S(T) = S_i(m,T)-S_i(w,T), D_R(T) = R_i(m,T)-R_i(w,T), and Y(T) denote the measured mutation effect. The frozen residual label is E(T)=Y(T)-D_S(T). With delta_T denoting a same-mutation target difference, the residual fitting error is

 delta_T D_R - delta_T E = delta_T(D_S+D_R) - delta_T Y.

Consequently, for squared, absolute or Huber loss applied to this error, residual target-switch supervision is exactly direct experimental target-switch supervision for H=S+R. Residual labels are a coordinate change, not independent new biological information. An ordinal/link formulation must be specified separately before this equivalence can be asserted for its actual loss.

## Target centering and normalized generation

Write S=bar(S)+C(S), where C is target centering and mean_T R=0. For generation logits L=log P0 + alpha*S + beta*R, define J=alpha*C(S)+beta*R. Then

 L=log P0 + alpha*bar(S) + J, with mean_T J=0.

These logits and the original logits produce exactly the same normalized 20-aa conditional distribution. The term alpha*bar(S) is a known binder-only offset, not an additional fitted prior. For nonzero beta, the fields map back by R=(J-alpha*C(S))/beta. Target centering imposes a useful identifiability convention but is not itself a new mechanism. A target-independent amino-acid field is invisible to target-switch supervision; centering removes that freedom while other softmax gauges remain.

## Numerical identity verification

9,000 mutation/target contexts; seed 20261010; 20 amino acids; no biological outcomes or models trained. Maximum translated-error difference: 1.7763568394002505e-15; MSE difference: 0; maximum design-probability difference: 5.551115123125783e-16. These results check implementation arithmetic, not experimental performance.

## Prior art and limits

Meli et al., 2021, Learning protein-ligand binding affinity with atomic environment vectors, doi:10.1186/s13321-021-00536-w, explicitly learns experimental affinity corrections to a frozen classical scorer (Delta-AEScore). This is a collision for residual binding prediction, not a claim that the exact protein-binder target-switch/20-aa conjunction was published there. Normalized energy-guided amino-acid distributions and target/off-target design are separately known. Exact historical conjunction: not established by this search. Historical novelty claim: NONE.

Finite network capacities, parameterizations, initialization and regularization can make training differ unless mapped consistently. Such a difference must be specified and compared to a parameter-matched direct target-switch control; the freeze currently does not establish one. Its first-gate wording also lacks numerical improvement, majority and bootstrap thresholds, so it is not yet an executable fully frozen advancement rule.

## Decision

Do not promote the four named ingredients as a demonstrated novel mechanism. Testable experimental residual signal may still be useful, but only an independently specified non-equivalent mechanism or additional evidence could support an architecture claim. Preserve the SR/SR2 and EGFR negatives; keep protected confirmation/final holdout sealed. This audit is not a biological rejection of every possible residual model.
