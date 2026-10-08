# Remaining category-head mechanism: specification and originality verdict

Date: 2026-10-08. Status: completed mathematical/prior-art audit, not a successor implementation. **No new architecture cleared.** `ARCHITECTURE.md` remains the canonical architecture document. This file supplies the exact comparison requested before another fit; it does not create another final architecture or replace a concurrent freeze.

## Repository evidence and scope

Live heads inspected: PR #5 `87ec8ce`, PR #6 `5c1506a`, V6 `6ef5153`, exact-mechanism branch `9615868`, audit PR #7 `0d58a77`. All are preserved. V8 is a sequence-representation comparison diagnostic; it did not implement the entire structure-prior/residual proposal. Its failed development result and unscored confirmation remain separate from the originality decision.

The original internal ESM-2/GATv2 prototype exists. The later structure-prior plus context correction is a conditional proposal. The tested joint V8 head is rejected under its frozen criterion. There is no implemented successor to label novel.

## Exact mechanism being checked

Suppress the position and fixed background in notation. Let `a` be a category, `w` its fixed reference, and `t` a context. The remaining proposed output and training score are:

```text
z(t,a) = log P0(a) + u(t,a)
P(t,a) = softmax_a z(t,a)
m(t,a,w) = u(t,a) - u(t,w)
D(a,w;t1,t0) = m(t1,a,w) - m(t0,a,w)
```

The optional shared-effect head is `q(a,w,c)` with no context identity. The original proposal trains it from separate control measurements. If it is uncoupled from `u`, fitting it cannot establish removal of shared effects from `u`. Optional panel centering and regularization follow the previously committed contract addendum and are not silently integrated here.

| Claimed feature | Mathematical/implementation role | Current verdict |
| --- | --- | --- |
| Fixed prior plus category correction | Normalized product `P0(a) exp(u(t,a))` | Valid construction; no new operator established |
| Multi-category output rather than a scalar reference-change score | A score for every category with shared context | Equivalent unrestricted score tables for the fixed-reference endpoint; neural inductive bias may differ |
| Same change compared across contexts | Crossed difference of a context/category field | Standard interaction contrast; identifies relative components only |
| Shared-effect head and nonlinear measurement adapter | A separately specified observation model | Prior art; identification depends on measurements and assumptions |
| Both contexts in a joint swap-subtracted head | Can represent nonpotential comparisons | Established generic operator; V8 development result failed |
| Structure/features plus all the above | A particular composition and information-sharing hypothesis | Exact full composition not established globally present or absent; novelty remains unproved |

## New result 1: category output does not automatically add expressivity

For fixed background/reference `w`, any category field defines the scalar score `s(c,t,a)=u(c,t,a)-u(c,t,w)`. Conversely any unrestricted scalar table on the nonreference categories defines `u(c,t,w)=0` and `u(c,t,a)=s(c,t,a)`. Both give the same `D` for every compared context pair. A finite multi-category output can also be evaluated category by category as a scalar function.

This is an endpoint/function-table equivalence under **identical input information and a fixed reference**. It is not a proof that specified finite neural networks have identical parameters, efficiency, regularization, gradients or generalization. A new category-sharing inductive bias could be a meaningful contribution, but its exact sharing rule must be stated and compared with known architectures. Merely changing output width cannot carry that claim.

A field additionally requires `m(a,b)+m(b,c)=m(a,c)` for the same context/background. An arbitrary pair-score function need not satisfy this. Changing backgrounds or supplying more inputs to one arm invalidates the simple equivalence. Do not claim equivalence to all possible mutation-effect predictors or arbitrary pair models.

## New result 2: crossed supervision leaves a precisely sized nullspace

For `T` contexts and `K` categories, collect the field into a `T x K` table. If all selected category comparisons are observed for all selected context comparisons, the crossed linear operator is:

```text
A = B_context tensor-product B_category
rank(A) = (T - c_context) (K - c_category)
```

Here each B is a graph incidence matrix and c counts its connected components, including isolated nodes. This follows from incidence rank and Kronecker-product rank. For two connected graphs, rank is `(T-1)(K-1)` and nullity is `T+K-1`.

In the connected case, the nullspace consists of context-only category offsets plus category fields shared by every context: `u'(t,a)=u(t,a)+r(t)+h(a)`. The context offset is a softmax gauge. A nonconstant shared category field **changes probabilities** despite leaving every crossed score unchanged. Centering fixes a representative by convention; it does not measure this field.

For an anonymous three-context/four-category example, six crossed directions are observed in twelve field entries. Adding three independently calibrated category log-odds at one context raises rank from six to nine, leaving only three softmax gauges. This identifies probabilities **only if the measurements truly supply those calibrated log-odds in the same units**. Continuous effects or ordinal labels do not automatically supply that bridge. A prior can supply an assumed anchor, not an experimentally identified one.

The formula applies to a Cartesian set of comparisons. With arbitrary missing crossed rows, build the actual operator and compute its rank; multiplying two graph ranks is insufficient. Removing one row from the anonymous complete reference-star example drops rank from six to five. This audit does not estimate new real-data coverage or use labels to select a favorable source.

## Executable witnesses and prior limitations

Reproducer: `scripts/research_audit/check_category_head_mechanism.py`. Result: `results/evidence_identifiability_audit_20261008/category_head_mechanism.json`.

```bash
python scripts/research_audit/check_category_head_mechanism.py --output /tmp/category_head_mechanism.json
```

Five anonymous seeds verify the product form, both fixed-reference table conversions, category path consistency, nullspace invariance and anchored ranks. Three connected/disconnected designs verify the conditional rank formula. Largest algebraic identity error is below `2e-15`. Probability changes under score-invisible shared fields range from 0.07845 to 0.79009. These numerical witnesses accompany the derivation; they are not domain experiments or historical originality proofs.

Two additional witnesses make existing measurement limitations explicit. With a sigmoid observation map, a purely shared latent change creates a nonzero crossed observed change; varying only the shared baseline changes that contrast from +0.01399 to -0.12309. This is a reversal of the **difference of effects**, not opposite signs of individual effects. Additive observed changes cancel exactly. Also, scaling a latent field and compensating its decoder preserves all observations while changing its softmax probabilities by 0.21372. A good learned measurement fit therefore does not by itself calibrate the categorical output.

## Primary paper and official implementation comparison

Detailed pins and reviewed locations are recorded in `mechanism_prior_art_sources.json`.

| Source | Verified scope | Boundary of comparison |
| --- | --- | --- |
| DSSA-PPI official `Leave_one_complex_out/model.py` | Classifier logits, softmax, reference/category log-odds and measured-effect prediction are directly connected in code | Establishes the category-probability-to-scalar-score pattern, not the full repeated-context prior/correction system |
| MoCHI, Genome Biology 2024, DOI `10.1186/s13059-024-03444-y`; official `pymochi/models.py` | Multiple trait layers feed specified transformations and selected observation outputs | Occupies joint latent-trait/measurement modeling; current inspected revision is not claimed to be the exact publication release |
| MAVE-NN, Genome Biology 2022, DOI `10.1186/s13059-022-02661-7` | Separates latent prediction from measurement processes; describes transformations of the latent scale compensated by the measurement map | Occupies generic measurement adapters and gauge/scale handling; does not validate this project's probability interpretation |
| Rijal et al., arXiv `2504.10388v1`, Section IV and Appendix D; official multi-environment notebook | Context one-hot tokens enter shared attention alongside input representations; paper evaluates transfer with some new-context training observations | New collision for generic context-conditioned attention and transfer; not evidence of zero-shot physical-context transfer or an identical structural generator |
| Chau et al., AISTATS 2022, Section 3.1 | Pair mapping minus swapped pair mapping; richer nonpotential comparisons | Generic V8 operator collision, not identical full neural/domain system |

Rijal's official notebook was inspected at `7cd6b516cc2097c1b89046db200f82c911fdef79`; context-token creation and concatenation, three attention layers and scalar output are present. No notebook was executed. The new lead rules out presenting generic multi-context attention/transfer as the missing invention. Physical-context features and zero-shot held-family transfer are different requirements, but their difference from this source alone does not clear originality against the other methods.

## Concrete successor requirements and decision

The most defensible remaining **research hypothesis**, carried forward from the existing addendum, is that a precisely specified feature-sharing rule improves prediction of context-dependent latent effects across unseen groups when both candidate and scalar control use the same measurement model. No distinct feature-sharing rule has yet been identified or cleared; the ingredients alone are prior art.

A successor specification must provide all of:

1. The exact new operator or sharing constraint, where it enters the existing information flow, and an explicit difference from the closest runnable implementation.
2. A statement of whether that difference changes expressivity, enforces a useful restriction, or changes learning efficiency. Different performance is not proof of expressivity or priority.
3. A counterexample or derivation under matching inputs where the claimed difference survives, or an explicit acknowledgement that it is a training/composition contribution.
4. A measurement contract connecting its outputs to the intended endpoint. If observations remain purely comparative, label the probabilities as model-derived and limit claims accordingly.
5. A comparison that holds feature information and observation decoder constant. Dataset eligibility and empirical benefit remain separate questions from historical originality.

**Decision:** reject output width, normalization, centering, shared-effect-head addition, generic context attention and swap subtraction as standalone novelty claims. Keep exact full-system originality unproved. Do not promote the rejected V8 head or the unimplemented full proposal into a final architecture. No defensible successor mechanism was found in this completed audit, and no additional fit is justified by it alone.

This checkpoint advances the architecture search by closing another concrete expressivity claim and specifying exactly what a successor must change. It does not guarantee that the search will find a unique architecture. Existing family/structure failures, protocol discrepancies and negative studies remain visible; none is rewritten to obtain a favorable result.
