# V13 matched-registration likelihood-ratio architecture audit — 2026-10-08

**Status: REJECTED_BEFORE_PRODUCTION_IMPLEMENTATION. Novelty claim: NONE. No biological/model fit performed. Original final holdout remains SEALED. V12 negative smoke remains binding and is not rescued.**

## Why V13 exists

V12 supplied a real matched-registration architectural null, but its frozen one-epoch reconstruction smoke failed the predeclared escalation rule. An independent audit also identified an important semantic limit: centering a hidden-state correction over a permutation orbit does not imply a centered or calibrated probability effect after nonlinear downstream decoding.

V13 therefore does **not** tune V12, relax its threshold, repeat its smoke, or reopen protected data. It asks a different architecture question: can the observed target-feature/geometry registration contribute to the final 20-amino-acid distribution only through an explicit **likelihood ratio against the matched registration-null orbit**, rather than through a hidden residual whose probability effect is indirect?

## Candidate architecture

For binder design position `i`, let the incoming target neighbourhood contain target states `t_1,...,t_m` and fixed geometry slots `g_1,...,g_m`. Let `R+` denote the observed registration. Let `Pi_i` be the frozen within-neighbourhood permutation orbit that preserves the target-feature multiset, geometry-slot multiset, receiver state, binder backbone and all model weights.

For amino-acid candidate `a`, define a shared registration scorer

`S_i(a, pi) = mean_k s_theta(a, h_i, t_{pi(k)}, g_k)`.

The V13 registration evidence is

`r_i(a) = S_i(a, id) - logmeanexp_{pi in Pi_i} S_i(a, pi)`.

The categorical design distribution is then

`p_i(a | B,T) proportional to P0_i(a | B) * exp(alpha * r_i(a))`,

where `P0` is a separately defined binder-only structural/sequence prior. `P0 + target correction`, exponential tilting and categorical softmax are **not** novelty claims; prior work already occupies those ideas. The only V13 candidate mechanism is the matched-registration likelihood ratio used as the target-specific evidence term.

## Exact consequences

### Registration-invariant null

If `S_i(a,pi)` is identical for every registration in the orbit, then `r_i(a)=0` exactly. Therefore candidate-specific target-only, geometry-only, receiver-only or constant terms that do not depend on target-feature/geometry registration cannot survive as V13 evidence.

### Common-shift cancellation

For any candidate-specific constant `c(a)`, replacing every orbit score by `S_i(a,pi)+c(a)` leaves `r_i(a)` unchanged. Thus a candidate-specific main effect cannot masquerade as registration evidence merely by shifting all registrations together.

### Explicit density-ratio meaning

`exp(r_i(a)) = exp(S_i(a,id)) / mean_pi exp(S_i(a,pi))`.

V13 therefore measures how much the observed registration is favored relative to its own matched orbit under the same candidate-aware scorer. This is a probability-space/evidence-ratio object before the final amino-acid normalization, not a claim that hidden-state averaging implies probability averaging.

### Upper bound when the identity is included

If the identity registration is one of `K` equally weighted orbit members, then

`r_i(a) <= log K`.

This is a genuine function-class/inductive restriction absent from an unrestricted residual. Negative evidence is not similarly bounded. A later implementation may not silently remove the identity from the null after seeing results; that would define a different architecture.

## Non-equivalence to V12 arithmetic centering

V12-style score centering would use

`c_i(a) = S_i(a,id) - mean_pi S_i(a,pi)`.

V13 instead subtracts a log-mean-exp. By Jensen,

`logmeanexp(S) >= mean(S)`,

with equality only when all orbit scores are equal. Therefore

`r_i(a) <= c_i(a)`

and the gap grows with null-orbit score dispersion. V13 is not merely a renaming of arithmetic centering. In the small-dispersion limit the two become close, so V13 must not claim a new function class solely from this difference.

`scripts/research_audit/verify_v13_registration_likelihood_ratio.py` numerically checks these identities without ESM-2, ProteinMPNN or biological labels.

## Why this is not a post-hoc rescue of V12

The completed V12 smoke remains negative under its own frozen rule. V13 changes the internal object being injected into amino-acid prediction: hidden arithmetic orbit centering is replaced by candidate-level matched-orbit log evidence. Any V13 experiment would require a new predeclared protocol and cannot be reported as V12 passing.

## Bounded prior-art audit before fitting

The following collisions are explicit and materially narrow the claim.

### Generic likelihood ratios / NCE / InfoNCE

Likelihood-ratio estimation, noise-contrastive estimation, softmax contrastive objectives and log-sum-exp normalization are established machine-learning machinery. V13 cannot claim any of these operators as new.

### Huang, Paul & Marks 2023 target-specific antibody EBM

*An Energy Based Model for Incorporating Sequence Priors for Target-Specific Antibody Design* combines target-conditioned structural energy with a pretrained marginal sequence prior. Therefore `sequence prior + target energy` is already occupied and cannot be the V13 novelty.

Primary source: OpenReview `Ejw5zOOgLp`.

### LOGICA 2026

LOGICA performs context conditioning and contrastive alignment directly in token log-likelihood space, preserving native categorical token heads and using matched/mismatched contextual likelihood margins. This is a close collision with any broad claim such as `contrast target-conditioned amino-acid probabilities against negatives`.

Primary source: arXiv `2606.18703`.

The inspected LOGICA formulation scores biological contexts and variants through contextualized token likelihoods and negative-sampling distributions. The bounded audit did not find a within-interface **feature-to-geometry registration orbit** used as an inference-time likelihood-ratio correction to a fixed-backbone 20-AA sequence prior.

### AgForce 2026

AgForce explicitly tries to prevent antigen blindness using framework dropout, gated bottlenecks, hyperbolic cross-attention, a candidate sequence distribution, Potts-like coupling and an antigen cycle-consistency head. Thus `forcing target information into residue distributions` is occupied.

Primary source: arXiv `2605.21610`.

### Energy-based and guided protein design

Protein EBMs, compositional EBMs, BindCraft/BECraft-style gradient guidance, ProteinGuide-style property guidance, DGIF and related guided inverse-folding methods already establish energy/logit guidance and pretrained-prior steering. V13 cannot claim those broad capabilities.

## Surviving narrow composition claim

The bounded search has **not** yet located an inspected protein sequence-design architecture that simultaneously:

1. keeps target features and interface geometry slots fixed as marginals;
2. changes only their within-neighbourhood registration;
3. uses the same candidate-aware scorer on actual and all matched null registrations;
4. converts the observed registration into an explicit log likelihood ratio against the matched orbit;
5. injects that ratio directly as a per-amino-acid correction to a separately retained binder-only prior.

This absence is not proof of global historical novelty. The defensible status is only `PLAUSIBLE_COMPOSITION_CANDIDATE relative to the inspected literature`.

## Fast-falsification rule

Before any biological fit, V13 must pass the algebraic verifier. After that, one more exact collision audit must focus specifically on protein models that use shuffled/decoy structural contexts in energy/logit space at inference, not merely as a training loss.

Only if the narrow composition survives should production code be written. Do not run a large benchmark first.

## Current decision

V12 is not promoted under its failed smoke. V13 is the next architecture candidate because it directly addresses a verified V12 semantic weakness (hidden centering versus decoded probabilities) without changing the protected data or rerunning V12.

**Novelty claim remains NONE.**

## Exact-computation collapse check

A stronger pre-implementation audit found a practical obstruction in the exact full-permutation version above. Let `A[j,k]` be the candidate-specific pair score for target feature `j` in geometry slot `k`, and let the registration score be the mean assigned score. Then the null partition is

`Z = mean_pi exp(mean_k A[pi(k),k])`.

With `W[j,k] = exp(A[j,k]/M)`, this becomes exactly

`Z = perm(W) / M!`,

where `perm` is the matrix permanent. `scripts/research_audit/verify_v13_permutation_partition.py` verifies the identity through `M=7` with maximum floating-point error `6.67e-16`.

This is not a cosmetic implementation detail. Brute-force registration enumeration grows as `M!`, and standard exact permanent algorithms remain exponential in `M`. A general fixed-backbone sequence designer cannot assume every interface neighbourhood is tiny. Replacing the exact partition by sampling, Sinkhorn, Bethe, or an independent-with-replacement null would change the scientific architecture and would need its own novelty/correctness audit.

**Decision update: the exact full-orbit V13 formulation is rejected as the production architecture before training.** Its likelihood-ratio idea remains informative, but the specific exact matched-permutation normalizer is not computationally acceptable as the main architecture.

This rejection uses no biological outcome and does not alter the negative V12 result.
