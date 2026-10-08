# Four concrete successor operators: completed search round

Date: 2026-10-08. Status: four operators specified, implemented as anonymous probes and compared with primary methods. **No novel architecture cleared.** One construction is retained as an engineering contract option. This is an audit result, not a replacement architecture freeze; `ARCHITECTURE.md` remains canonical.

The specification, executable probe and five-seed result were first saved at `542a6437878baca7501a6a58a3cd94c46664c999`. This decision follows those probes and the completed primary-source comparison. No domain model was fitted, no new domain predictions were made, and neither protected holdout nor V8 confirmation was accessed.

## What was actually attempted

Let A be the fixed linear map from a context/category field to its recorded crossed comparisons, v the raw correction, M a fixed diagonal zero/one support mask, B a graph incidence matrix, and + the Moore-Penrose inverse.

| Candidate | Concrete operator | Mathematical effect | Originality verdict |
| --- | --- | --- | --- |
| S1: observable correction | `u = A+ A v` | Changes unobserved field components; preserves every recorded comparison and its primary-only gradient | Generic projection/observable-null decomposition is established; no new standalone mechanism |
| S2: support-restricted correction | `u = (A M)+ (A M) v` | Preserves support zeros and every recorded comparison of `M v` | Valid engineering contract option; constrained minimum-norm projection is established; full composition unproved |
| S3: scalar plus cycle comparison | `d = B s + (I - B B+) h` | Adds pair-specific cycles, but a scalar node decoder removes them | Existing Hodge/preference mechanism; cannot make a single scalar field represent a nonzero cycle |
| S4: spectral shrinkage | `u = (A^T A + lambda I)^-1 A^T A v` | Changes recorded comparisons and shrinks weak directions | Exactly the minimizer of a standard ridge/Tikhonov problem, not a newly introduced operator |

The passed probe checks establish these mathematical effects under their assumptions. They do not establish usefulness on domain data or historical absence of an exact composition.

## S1: a meaningful output restriction, but no new primary signal

Write R=A+ A. Since A R=A, any primary loss `L(A u)` equals `L(A v)` when u=R v. Its raw-field gradient is also unchanged. By the chain rule, this holds for a differentiable feature model producing v as long as A is fixed and there are no additional losses depending separately on u.

In the anonymous witnesses, probabilities change by 0.12099–0.31490 while recorded comparisons agree numerically. This is a change to score-invisible output choices, not evidence that paired supervision learned a better probability distribution. Coupled regularization, absolute labels, a changing A, or queries outside A can produce differences; those are separate mechanisms/endpoints and are not covered by the equality.

Primary comparison: Schwab et al. explicitly project residual networks onto operator null spaces in arXiv `1806.06137v3`, Section 1.3 and Definition 3.2. Their construction adds a learned **null-space** component, while S1 retains an **observable** component; do not call those identical architectures. The Moore-Penrose decomposition itself is established. RegNets additionally treat controlled learning in the complementary space and classical spectral regularization (DOI `10.1007/s10851-019-00911-1`). These sources reject generic operator-aware projection as the invention, not every possible new composition.

## S2: a concrete resolution of the support/centering conflict

Set C=A M and R_M=C+ C. The minimum-norm representative of the masked raw comparisons is `C+ (C v)=R_M v`. Because `range(C+)` lies within the supported coordinate space:

```text
M R_M = R_M
A R_M = A M
```

Thus u=R_M v has zero unsupported coordinates and preserves all comparisons of M v. It also has the same comparison-only raw-field gradient as the simple masked head. It selects a representative within the supported space; it does not infer missing effects from the comparisons.

For the connected, fully crossed anonymous example, unrestricted projection equals joint context/category centering. When one context has zero support, unrestricted centering introduces a nonzero field there (0.33652–0.59710 across seeds). S2 preserves the zeros and the same recorded contrasts, but yields different probabilities (0.08312–0.22379). It omits across-context mean-zero centering: those two representative conventions cannot be silently equated.

Forcing both unrestricted centering and support by projecting onto their intersection is a different model. In the witness it leaves three directions instead of the six available to the support-restricted operator, and changes recorded masked scores by 0.67803–1.32199. The intersection is not empty (it contains zero); the problem is loss of representable contrasts.

**Retain S2 as a possible contract repair, not as architectural novelty.** If implemented in the real model, it needs a separately versioned configuration because it changes the probability contract. The mask and A must come from permitted, frozen inputs without outcome-role shortcuts. A can describe which comparisons are queried, but query metadata alone is not evidence of training support in an unseen group. The inference panel/query rule, regularization and probability interpretation remain explicit requirements. The historical structure gate failure is not repaired by this algebra.

The reusable NumPy prototype is `scripts/research_audit/fixed_support_projection.py`, class `FixedSupportProjection`. Its constructor accepts only a matrix, binary support and frozen rank tolerance. `correct` supports batches; `compare` applies the original matrix; metadata describes rank without interpreting it as uncertainty. It supplies no measurement values, probability calibration or neural training integration. Zero support or zero observations return zero correction. Shape, nonfinite-value and nonbinary-mask checks are exercised by the probe runner.

The identities above concern the exact Moore-Penrose operator. The prototype uses a relative singular-value cutoff of `1e-12`; discarded near-zero directions can change tiny recorded scores. For a discarded-singular-value bound tau, the restricted observation error is at most `tau ||v||_2` in exact spectral arithmetic. A boundary witness explicitly discards a `1e-14` direction and records its score change. Do not describe a numerical cutoff as unconditional exact preservation for all matrices.

## S3: cycles require a genuinely pair-specific output

The cycle term lies in the orthogonal complement of the gradient space. Consequently `B+ (I-B B+)=0`: adding it changes pair scores but not the node field recovered by the minimum-norm scalar decoder. In the triangle witness the cycle sum is three and each pair changes by one, while decoded node probabilities do not change.

A separate pair-comparison output can represent this effect. One distribution derived from a scalar field cannot reproduce the same nonzero additive cycle. The cycle can describe comparison inconsistency; it is not automatically a physical context-specific effect in the project's intended endpoint.

The CA-BIBT primary preprint `2601.07158v3`, its combinatorial decomposition and attribution sections, explicitly separate covariate, residual gradient and cycle flows under identifiability constraints. It is a Bayesian comparison model, not an identical neural categorical generator. It occupies the generic covariate/gradient/cycle decomposition; no new operator priority is supported here. Earlier Hodge ranking and swapped-pair preference results remain applicable.

## S4 and two apparently new weighting ideas

S4 is the unique minimizer of

```text
0.5 ||A u - A v||^2 + 0.5 lambda ||u||^2, lambda > 0.
```

The normal equations and an independent singular-value formula agree in the probes. Unlike S1, it changes recorded scores. Its positive shrinkage values retain the same observable function space (rank six in the witness); it changes regularization rather than adding a new representable direction. RegNets Section 2.1/4.1 explicitly covers the classical Tikhonov formula. No claim of new shrinkage mathematics survives.

For invertible positive row weighting W, `row(W A)=row(A)`, so the hard orthogonal row projector is unchanged. Merely putting confidence weights before that projector does not create a confidence-sensitive operator. Repeating rows five times also leaves it unchanged. Statistical precision can change with additional independent observations despite constant rank; the projector is not an uncertainty estimate. Zero row weights change which observations are retained and require a separate missing-data rule, not a post-outcome deletion.

## A closer official neural implementation found during continuation

Chen and Davies' DDN (ECCV 2020, arXiv `1911.11028v3`) explicitly learns range and null-space residual components. Sections 2.2/3 give the decomposition and neural construction. Official code at `edongdongchen/DDN@9b838effb8af5ed77485005d3c1fd75342a36127`, `network_arch.py`, routes one branch through the range operator and another through its complement, with independent and cascade configurations.

This is a stronger neural prior for generic support/observability decomposition than a linear-algebra citation alone. It does not contain the exact project's context/category supervision or local support contract. The inspected super-resolution operator uses image down/up-sampling routines; its numerical projector properties were not assumed to equal our exact Moore-Penrose probes, and no official training or imaging benchmark was reproduced.

One institutional search result linked the DDN title to an unrelated capsule-network PDF. That mismatch was detected and excluded. The correct conference PDF is `https://www.ecva.net/papers/eccv_2020/papers_ECCV/papers/123730511.pdf`; full author HTML and official code were inspected. Source pins and exclusion notes are in `successor_operator_prior_art.json`.

## Validation and decision

Run `scripts/research_audit/probe_successor_operator_search.py` with an output path. Five seeds verify projector identities, primary gradient equality (including an independent finite-difference check), support constraints, intersection capacity loss, cycle decoding and ridge normal equations. Largest exact-identity error is `1.43e-14`; largest finite-difference gradient error is below `4.8e-10`. Numerical tolerances do not constitute a proof of historical novelty; the identities also have explicit derivations above.

S1, S3 and S4 supply no new standalone operator claim. S2 is retained as an implementable support/measurement contract option, with the same limitation and no priority claim. Exact full-system composition originality remains unproved. None justifies promoting V8 or starting another fit as if an original architecture had been found.

The architecture search has now tested concrete alternatives, not just audited the old name. A surviving new method still needs a nontrivial information-sharing or learning mechanism beyond these established constructions. Broad inability to find an exact identical system is not proof of originality, and neither a negative nor a positive benchmark supplies that proof. This round does not exhaust every possible architecture or complete the research project.
