# Independent registration-candidate audit, 8 October 2026

Status: **no empirically supported successor cleared; V12 failed its frozen smoke escalation rule.** Narrow composition originality remains unproved. No first-ever or groundbreaking claim is supported. This document audits an existing concurrent candidate rather than claiming to have invented or implemented it in this independent branch.

During final verification the concurrent branch advanced to `3530b3bc7e813a160fba223321f9a0b662b0aa22` with its completed negative smoke result. The production source and tests are unchanged from the implementation pin below. The final decision incorporates this newer evidence rather than promoting the earlier pre-result hypothesis.

## Concrete architecture now available

The live branch inventory revealed additional V9/V10/V11/V12 work after the preceding four-operator round. The inspected V12 checkpoint is `research/v12-counterfactual-geometry-residual-20261008@b8f9242c08dce76b08c271bada8e03ced0b8bc77`. Its production block is `src/interface_esm/registration_interaction.py`, blob `b1defd85fde700e907555cea3567cc7d48bc7dc7`.

For one receiver, let x_j be the incoming feature vectors, z_k the geometry-slot vectors and b the receiver state. The implemented shared pair function is

```text
P[j,k] = W_out SiLU(W_query b + W_key x_j + W_edge z_k)
C(P)   = mean_j P[j,j] - mean_(j,k) P[j,k]
output = b + tanh(gate) C(P)
```

The gate starts at zero. The existing sequence model surrounds this block; its base/native head is not newly invented. The candidate constraint is the fixed-marginal registration contrast inside the residual path, not ESM-2, GATv2, output width, generic adapters or subtraction.

The concurrent production-gate document reports eight focused tests and 151 passing regression tests with three skips. These counts are **reported by that pinned branch**, not independently rerun here. Torch is unavailable in this environment; no production model training, domain prediction or protected data evaluation was performed in this audit. The independent executable here is NumPy and uses anonymous arrays.

## Exact properties and exact limits

### 1. The production fast formula is valid for its stated pooling

For M slots, write H = I - 11^T/M. Two-way centering gives H P H, independently for each output channel. Its observed diagonal mean equals

```text
trace(H P H)/M = trace(P)/M - sum(P)/M^2.
```

Across all M! row permutations, each row occupies each column with probability 1/M. Therefore the null mean of the pair-message diagonal average is the all-cell average. C is exactly the observed pair mean minus the full uniform permutation mean, with O(M^2) pair evaluations.

This is a theorem about fixed per-pair messages and mean pooling. It is not a general O(M^2) implementation of the earlier full normalized-attention orbit. For attention, both numerator and denominator can depend on the registration. In general E[N/Z] differs from E[N]/E[Z]. The independent two-slot witness gives 2.3844707107 versus 2.3071097751. The production V12 pair-pooling head and the earlier GATv2 orbit check are related constraints with different aggregator classes; do not call their numerical mappings identical.

### 2. A real null restriction survives

For P[j,k] = c + f(x_j) + q(z_k), C is zero. Identical incoming feature vectors or identical geometry slots also produce zero. Jointly reordering both sets preserves C. Under a complete row-permutation orbit the mean C is zero.

Thus this branch excludes additive marginal messages for every parameter setting satisfying that additive form. An unrestricted adapter need not satisfy this null. It can nevertheless represent the V12 output, so the claim is a restricted inductive bias, not greater universal expressivity.

The nonlinear shared pair function is not necessarily one fixed bilinear interaction on raw scalar inputs. A scalar SiLU witness yields contrast 0.38079708 at unit inputs and 0.96402758 at doubled inputs, rather than the fixed-bilinear prediction 1.52318831. This excludes that specific collapse only; nonlinear fusion and interaction centering remain established mathematics.

### 3. A zero readout does not certify absence of all interaction

For a scalar M-by-M table, the centered-table space has dimension (M-1)^2. The observed diagonal-mean functional has rank one for M >= 2, leaving a kernel of dimension (M-1)^2 - 1 within that space. This is a statement about the table/readout, not the dimension of a fixed-width learned model.

The explicit centered table

```text
[[ 0,  1, -1],
 [-1,  0,  1],
 [ 1, -1,  0]]
```

has norm sqrt(6) but observed readout zero. One cyclic row reassignment gives readout -1. This does not contradict the intended one-way implication: a nonzero readout needs a registration-sensitive component. It rules out interpreting zero as a complete detector of all possible dependence.

### 4. Uniform empirical centering is not a statistical or causal guarantee

C is the expectation of the learned pair function against the signed empirical measure

```text
empirical joint pairing - product of empirical marginals.
```

For fixed learned features phi and psi and a separable product pair function, this is their empirical cross-covariance. The generic construction is old; it is not automatically HSIC, an independence test, a calibrated uncertainty measure or proof of a physical causal effect.

Under an auxiliary IID paired-sample model with fixed pair function, the expected empirical contrast is (1 - 1/M) times the population joint-minus-product contrast. Excluding diagonal pairs from the null produces M/(M-1) C for M > 1. This is a standard finite-sample correction, not a new architecture. Real neighbourhoods need not be IID samples, and the implemented empirical permutation contrast is exact for its own definition. Do not silently change the frozen V12 normalization.

Exact enumeration of independent binary pairs at M=3 has mean approximately zero but standard deviation 0.4714 and maximum absolute realization 0.8889. A nonzero finite-neighbourhood branch is therefore not, on its own, evidence of statistical dependence. The finite-size factor also shows that deletion of additive density-only effects does not make every interaction response independent of neighbourhood size.

### 5. Hidden centering is not probability centering

Zero orbit-mean hidden correction does not imply zero orbit-mean decoded probabilities. A two-category softmax witness with base logit difference one and corrections +1/-1 changes the orbit-mean probability despite exact zero mean correction. Nonlinear later layers create the same general issue.

The zero-start identity is a separate valid property. After the gate opens, do not transfer a hidden-space null directly into calibrated probability, quality separation or measured interaction claims.

## Fresh closest-method comparisons

These comparisons concern inspected mechanisms, not an exhaustive world search.

| Primary method | Occupied mechanism | Difference from the inspected production candidate |
| --- | --- | --- |
| Lengerich et al., AISTATS 2020, Sections 3–5 | Two-way interaction purification with a specified weighting distribution | Post-hoc additive-model decomposition rather than this internal local registration readout |
| Gretton et al., NeurIPS 2007, Section 2 | Centered cross-covariance operators, HSIC and biased/unbiased empirical estimates | HSIC measures a squared RKHS operator norm; V12 is a learned signed vector readout |
| US20240362420A1, published 31 October 2024, detailed description Eqs. 2–3 | Double-centered matrices inside a neural attention construction | Distance-matrix covariance/context readout rather than the observed cross-modal pair diagonal minus all-pair mean |
| Official DGI code, pinned below | Shared encoder applied to original and feature-shuffled inputs with fixed graph adjacency | Contrastive training discriminator; ordinary actual embedding returned at inference, without a hard local orbit-centered residual |
| LM-Design, ICML 2023, Section 3/Appendix B | Structural adapter inside a pretrained language model with a native sequence interface | Inspected multihead structural cross-attention/bottleneck FFN does not specify this local registration constraint |

The patent publication is used as a technical disclosure comparison; no patent-coverage or legal conclusion is made. It strengthens rejection of generic neural double-centering priority without establishing an identical protein architecture.

Official DGI pin: `PetarV-/DGI@61baf67d7052905c77bdeb28c22926f04e182362`. `models/dgi.py` uses the same GCN for actual/shuffled features, and `execute.py` shuffles features with unchanged adjacency and trains a discriminator. `embed()` returns the actual embedding. Full-paper retrieval was blocked, so this new exact code claim rests on the inspected official implementation.

Fresh LOGICA full-text retrieval failed; its search abstract and existing concurrent discussion are not counted as a newly completed exact comparison. Source URLs, inspected sections, code hashes and exclusions are in `registration_candidate_prior_art.json`.

## Originality verdict

- **Generic operator priority:** rejected. Group averaging, empirical joint/product contrasts, covariance and interaction purification are established.
- **Generic neural centering or graph feature shuffling priority:** rejected. Newly inspected neural disclosures and official DGI code provide explicit precedents.
- **Exact local registration-constrained sequence-adapter composition:** no identical composition was found in the bounded newly inspected set. Retain as a hypothesis, with moderate search coverage rather than novelty clearance.
- **Useful, groundbreaking or publication-ready result:** unsupported by the completed smoke. The frozen empirical escalation gate failed; do not promote this candidate under that recipe. That failure does not prove historical non-originality or universal architectural failure.

No universal negative search proves historical absence. No architecture accuracy test establishes first invention. Benchmark evidence is needed for usefulness claims; mechanism comparison is needed for originality claims. Either can fail independently.

## Current next work, without altering the concurrent freeze

The concurrent branch completed the frozen small optimization/mechanism smoke comparison with its pre-outcome derivative amendment at `3530b3bc7e813a160fba223321f9a0b662b0aa22`. Independent recomputation of all five saved family-macro NLL means agrees within `4.45e-16`. V12 minus standard actual NLL is `-0.0000020849744`, passing the first `<= +0.02` condition. Registration-utility difference is `+0.0000004579591`, failing the required `>= +0.005` condition. The conjunction is false, matching the saved decision. Arithmetic validation is in `registration_candidate_smoke_arithmetic.json`.

This independent check reconstructs means and gate arithmetic, not the training run, bootstrap intervals or exact split membership. The saved run reports 74 examples/43 family groups and no original-validation/final-holdout scoring. It is a one-seed, one-epoch reused-training diagnostic, not independent confirmation. Do not duplicate or rescue that run, alter thresholds or open a protected holdout.

For a later, separately frozen attribution study, an ordinary parameter-matched GAT arm alone does not isolate centering because it also changes message/aggregation class. An uncentered version of the same pair function and a centered bilinear control would separate the restriction from nonlinear pair modeling. This is a methodological control requirement, not an instruction to modify the current frozen smoke or claim those controls have been run.

This audit preserves the concrete V12 implementation and negative result. It does not recommend its immediate empirical escalation. A later revisit needs a separately justified, predeclared scientific reason; the baseline-attribution controls above do not retroactively invalidate or change the completed gate. No other new candidate has been cleared here. The existing source/structure/family limits still apply; reconstruction diagnostics do not establish independent measured interaction benefit.

## Reproducibility and recovery

Run `scripts/research_audit/audit_registration_candidate.py --output PATH`. Five seeds and sizes 2–5 verify exhaustive permutation means, signed-measure equivalence, additive cancellation, edge-order invariance and neural finite-difference equality. The independent gradient comparisons are between equivalent formulas, not a production Torch gradient rerun. Additional exact counterexamples establish each boundary above.

The saved smoke arithmetic also has an executable reproducer: `scripts/research_audit/verify_registration_smoke_arithmetic.py`. Give it the exact saved `result.json`, an output path and `--expected-blob-sha e1bdf0868e2cd4ca82ee8090300052f8b52f89b3`. It checks the Git object digest before reading aggregate means or gates. The independent NumPy run passes, confirms no escalation, and records the input SHA256 in `registration_candidate_smoke_verification.json`. No raw per-example output is copied into this branch.

First independent probe/source checkpoint: `1c101f88bd99f0fb9d179f8caa84a6f71bcb0b19`. The later checkpoint adds the downstream-probability boundary, completed smoke arithmetic and this decision. Preserve all earlier negative studies, PR #5/#6 and every concurrent branch. This audit neither implements a domain optimizer nor changes the concurrent production block.

