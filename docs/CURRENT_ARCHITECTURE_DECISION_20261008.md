> **2026-10-09 status correction:** V17 was concurrently rejected for exact linear aggregation collapse, now independently verified on 135 anonymous cases. V14 triadic follow-up failed, V15 was rejected before fit, and V16 was downscoped. No validated novel successor is finalized. The separate local-swap V14 route remains unvalidated. Read [ARCHITECTURE_VERDICT_20261009.md](ARCHITECTURE_VERDICT_20261009.md). The older checkpoint below is preserved as history.

# Current architecture decision — V14 — 2026-10-08

**Latest empirical decision:** the triadic route published a negative smoke at 2c5711d8218efa6dc465d75e5ed3e4cd6f7d4de2. Its frozen do-not-escalate decision is independently reproduced. See [V14_TRIADIC_SMOKE_INDEPENDENT_VERDICT_20261008.md](V14_TRIADIC_SMOKE_INDEPENDENT_VERDICT_20261008.md). The local-swap route below remains separate; no successful successor is cleared.

**Continuation update:** a distinct triadic V14 route now has production code at 5fdacbe97a739c1d93cddcef7669ed33612d1f75, following its initial proposal at b9d5d7bcbaf5ace31cbe0c855207a2b17ad198f5. Its extra category centering is equivalent to a common score shift under restricted category normalization; full-vocabulary loss is a separate qualification. See [V14_TRIADIC_EQUIVALENCE_VERDICT_20261008.md](V14_TRIADIC_EQUIVALENCE_VERDICT_20261008.md). The local-swap implementation described below remains a separate route. Both have production components; neither has a saved successful empirical result at the inspected heads.

**Concrete current candidate: V14 local-swap registration evidence. Code exists. Historical novelty and practical benefit are unproved. This is a sequence-scoring component that requires supplied geometry; it is not a complete de novo generator or docking engine.**

This document consolidates the current repository architecture and independently audits its generic operator. It does not introduce a new biological generation or optimization procedure.

## What the component does

| Block | Role |
|---|---|
| Frozen encoder and original prediction head | Retain the existing sequence representations and baseline category scores |
| Shared context scorer | Score pairings between the same input features and the same supplied geometry slots |
| Local reassignment comparison | Compare the observed pairing with every single pairwise swap, including the unchanged pairing |
| Local contrast and scalar gate | Form a neighborhood-normalized score and add a gated correction directly to the relevant category logits |
| Output | Sequence scores; supplied geometry is an input, with no coordinate or pose generation |

In ordinary language, V14 asks whether the particular arrangement of the supplied context is favored compared with nearby rearrangements of that same context. It does not equate this score with physical success.

The implementation is pinned at commit `8a44de502119654b30028454c8ee7cdb70938169` on `research/v14-local-swap-registration-20261008`. The production source is `src/interface_esm/local_swap_registration.py`, Git blob `571a350fa2e1b0d5af99f66a494b013dd2763af1`. It preserves a frozen encoder and uses a scalar gate initialized at zero. Source inspection confirms the supplied graph and vocabulary-logit output contract.

The retained baseline is frozen ESM-2. The implemented V14 attribution comparator uses the same scorer parameters and an observed-assignment-only readout. These are existing repository components, not an independently validated new end-to-end system.

## Why the current candidate changed

| Candidate | Repository decision |
|---|---|
| V12 arithmetic registration contrast in intermediate representations | Its saved smoke failed the original advancement rule; retain the negative result |
| V13 exact full-permutation normalization | Rejected before production fitting because its partition is a matrix permanent |
| V14 local pairwise-swap normalization applied to category scores | Implemented candidate; local comparison is tractable, performance result not saved at the inspected head |

V14 is not a successful rerun of V12. Its distinct scope must retain its own decision and evidence history.

## Independent generic operator assessment

All equations and probes here concern anonymous finite score arrays. They do not generate sequences or make domain predictions.

Let `g(x)` be an observed assignment score, and let `N(x)` contain that assignment plus every pairwise swap. For `M` slots the neighborhood size is `K = 1 + M(M-1)/2`. The local score is:

`r(x) = g(x) - logsumexp(g(y): y in N(x)) + log K`.

This equals `log K + log p_g(x | N(x))`, where `p_g` is the locally normalized exponential score. Thus its generic normalization is an established neighborhood contrastive conditional score.

**Primary prior-art comparison:** Smith and Eisner, ACL 2005, [Contrastive Estimation: Training Log-Linear Models on Unlabeled Data](https://aclanthology.org/P05-1044.pdf), Eq. 2 and Sections 2.2–3, define conditional normalization over a neighborhood containing the observed example and perturbations. Section 4 explicitly includes adjacent transpositions. This supports a generic operator collision, not identity with the complete domain-specific implementation: V14 uses all pairwise swaps, a different scorer and an inference-time correction. The older paper does not establish that exact composition.

If all corrected categories share the same K, the log-K constant cancels when normalizing only those categories. It does not cancel across an unrestricted vocabulary when only a subset receives the correction. Likewise unchanged logits outside the corrected subset do not imply unchanged probabilities after a full-vocabulary softmax.

For an anonymous pair table A, define each swap increment by:

`delta[j,k] = (A[j,k] + A[k,j] - A[j,j] - A[k,k]) / M`.

The observed score cancels from the local contrast; the result depends only on these exchange increments. Consequently:

- Adding any antisymmetric table leaves the local readout unchanged.
- Transposing the pair table leaves the local readout unchanged.
- Additive row/column effects cancel.
- A change involving a three-cycle can be invisible to every one-swap comparison.

On the row/column-centered interaction space, dimension `(M-1)^2`, the swap-increment map has rank `M(M-1)/2` and kernel dimension `(M-1)(M-2)/2`. To see this, decompose a centered matrix into symmetric and antisymmetric parts. The latter is invisible. If a symmetric table has zero swap increments, its entries satisfy `A[j,k]=(A[j,j]+A[k,k])/2`, which is additive; centering forces it to zero. This proves injectivity on the symmetric centered subspace. The final scalar readout compresses the swap increments further.

The preceding concurrent V14 verifier already reported a three-cycle witness. This audit independently reproduces that boundary and generalizes it to the centered-space rank calculation; it does not claim first discovery of the witness or historical originality of the mathematics.

A second anonymous witness demonstrates a calibration limit. Averaging exp(r) over all six assignments of a 3-slot table gives approximately **0.951938626668** for the local score, whereas the corresponding full-orbit score gives **1.0**. Local conditional normalization is valid. It must not be relabeled global uniform-orbit normalization or a calibrated physical probability.

The complete local null requires quadratic swap arithmetic after the pair table is available. The total scorer computation also includes hidden dimensions and output categories; “quadratic in M” does not mean zero overhead or demonstrated large-neighborhood practicality.

## What has actually passed

The independent NumPy audit checks five seeds, sizes 2–7 and four anonymous categories: 30 configurations. It compares fast increments with explicit swapped assignments, verifies conditional-score and cancellation identities, tests antisymmetric and transpose invariance, and checks joint relabeling. Maximum identity error is approximately `8.88e-16`. Seven rank checks for M=2–8 pass. A deterministic repeat reproduces the saved aggregate output.

Reproduce from the audit branch:

```bash
python scripts/research_audit/audit_local_neighborhood_limits.py \
  --output /tmp/local_neighborhood_limits.json
```

The concurrent implementation-gate document reports eight focused tests and 161 repository tests with three skips at its implementation checkpoint. Those are **reported production checks**, not independently rerun here: Torch is unavailable in this runtime. The inspected head also adds a separate smoke freeze, runner and smoke tests; the earlier reported count must not be presented as a fresh full-suite rerun of all later additions.

## Decision and remaining evidence

| Question | Verdict at the inspected checkpoint |
|---|---|
| Do we have a specified architecture and production source? | Yes, V14 |
| Do independent generic mathematical checks pass? | Yes, within the stated local scope |
| Is the generic contrastive normalization new? | No |
| Is the exact domain-specific composition historically original? | Unproved; no exhaustive exact-match exclusion |
| Has V14 demonstrated performance improvement? | No saved performance result at the inspected head |
| Is it a validated de novo generator or docking tool? | No |
| Has the user's requested “everything complete” outcome been achieved? | No; the specification and operator audit are complete, scientific validation is not |

A separately frozen one-epoch nested development screen exists on the concurrent branch. This audit does not start fitting, alter its thresholds or open protected data. Its future result, if produced, would be an engineering advancement decision rather than independent physical confirmation. The sealed final holdout and V8 confirmation remain untouched here.

The current assessment candidate is **V14 with a bounded local claim**. It is not cleared for “groundbreaking”, “perfect” or established-novelty language. Preserve PR #5, PR #6, V12/V13 failures and concurrent V14 work.
