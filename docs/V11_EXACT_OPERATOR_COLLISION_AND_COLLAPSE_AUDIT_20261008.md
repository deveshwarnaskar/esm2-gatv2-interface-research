# V11 exact operator collision + collapse audit — 2026-10-08

**Status: `V11_OPERATOR_ROUTE_REJECTED_BEFORE_TRAINING`. Novelty claim: NONE. No biological benchmark or model fit was run. Original final holdout remains SEALED. PR #5/#6 and all negative checkpoints remain untouched.**

This audit follows `V11_CONTEXT_INTERVENTION_COMMUTATOR_CANDIDATE_20261008.md`. Its purpose was to try to destroy the candidate mathematically and by exact mechanism comparison before spending compute. It succeeded: both the raw V11 form and the V11b off-site refinement collapse to already-familiar operator classes.

## 1. Raw V11 candidate

The proposed target-specific correction was the finite composition defect

`D_i(T,H) = A_T(M_i H) - M_i(A_T H)`,

where `A_T` is a target-conditioned adapter and `M_i` replaces or masks the hidden state at design position `i`.

The idea looked nontrivial because the defect is forced to zero when the two operations commute. That property is real, but it is not sufficient to make the protein-design mechanism distinct.

## 2. First collapse: position-separable adapters

Write the target-conditioned residual adapter as

`A_T(H) = H + G_T(H)`.

If the adapter is position-separable over binder states,

`G_T(H)_j = g_T,j(H_j)`,

then for every `j != i`, the two composition orders are identical and cancel. At the intervened site the defect is simply the ordinary adapter response evaluated on the replacement/masked hidden state.

Therefore a nonzero **local** V11 commutator can reduce to the standard masked structural-adapter path already represented by LM-Design/PocketGen-like architectures. Writing that response as a commutator does not create a new operator.

The raw local V11 form is therefore rejected.

## 3. V11b attempted refinement

To remove the trivial local term, V11b introduced an off-site projector `Q_i` that zeros position `i` and keeps every other binder position:

`D_i^off(T,H,a) = Q_i [ A_T(M_i^a H) - M_i^a(A_T H) ]`,

where `M_i^a` replaces position `i` with a candidate-specific hidden value.

A first sanity check showed a useful-looking property: for a position-separable adapter, the off-site defect is exactly zero, while a target-conditioned cross-position mixing adapter can produce a nonzero off-site defect. That result is archived in `results/v11b_offsite_commutator_20261008/sanity.json` and remains valid.

However, a stronger algebraic audit shows that the refinement is still not a distinct operator.

## 4. Exact second collapse: V11b is an off-site perturbation field

The site intervention `M_i^a` changes only position `i`. Therefore for every `j != i`,

`[M_i^a(A_T H)]_j = [A_T H]_j`.

Since `Q_i` removes position `i`, it follows identically that

`Q_i M_i^a(A_T H) = Q_i A_T(H)`.

Substitution into the V11b definition gives

`D_i^off(T,H,a)`

`= Q_i [ A_T(M_i^a H) - M_i^a(A_T H) ]`

`= Q_i [ A_T(M_i^a H) - A_T(H) ]`.

So the off-site commutator is **exactly the off-site finite-difference perturbation field of the target-conditioned adapter** between an intervened and original hidden state.

No approximation, linearization, separability assumption or training result is needed for this identity. The only condition is the one already built into the proposed intervention: `M_i^a` changes a single site and `Q_i` removes that site.

Therefore the V11b commutator notation does not define a new operator class.

## 5. Numerical verifier

`scripts/research_audit/verify_v11b_delta_equivalence.py` checks the identity using deliberately nonlinear, cross-position target adapters over seven frozen random seeds.

For every seed:

- the V11b signal itself is nonzero;
- the commutator-form signal and the ordinary off-site intervention-difference field agree exactly to floating-point precision;
- maximum absolute equivalence error is `0.0` in the archived run.

Archived result: `results/v11b_delta_equivalence_20261008/equivalence.json`.

This is a mathematical implementation check only. It uses no biological labels, no ESM-2 fitting, no ProteinMPNN fitting and no protected benchmark.

## 6. Why the collapsed object is already crowded

Once written in its exact simplified form, V11b is no longer an unusual order-sensitive construction. It is a residue-indexed hidden-state perturbation field produced by comparing an intervened/mutant representation with its reference representation and retaining effects away from the changed site.

That broad object already has close prior art.

### RipplePLM — especially close representation collision

RipplePLM (Lv et al., arXiv:2610.01891, submitted 2026-10-01) explicitly constructs a residue-level **Mutation Perturbation Field** from a frozen ESM-2:

`Delta = H_mutant - H_wildtype`.

The paper emphasizes that mutation-induced representation changes extend beyond the mutation site, preserves the full residue-indexed field, and uses predicted contact structure to organize direct and multi-hop distal effects through Direct-Distal Cross-Attention.

RipplePLM is a mutation-effect generation model rather than this project's fixed-backbone sequence designer, so it is not an identical end-to-end system. But it directly occupies the key representation idea to which V11b collapses: a nonlocal ESM-style perturbation field induced by a residue change.

### Sparse causal pLM mutation work

2026 sparse-circuit work on ESM-2 mutation-effect prediction uses activation interventions/patching to identify hidden features and residue contexts that causally mediate mutation scores. This independently establishes that internal interventions and nonlocal mutation effects in pLM representations are active prior art.

### Structural-adapter collision for raw V11

LM-Design (ICML 2023) implants a lightweight structural adapter into a pLM for inverse folding. PocketGen (Nature Machine Intelligence 2024) uses masked design residues, a frozen pLM and a structural cross-attention adapter. These are strong collisions with the raw V11 local masked-adapter interpretation.

### Generic commutator collision

Recent transformer work uses commutator defects or Lie-bracket-style order effects for neural operators/training updates. Therefore even the generic mathematical idea of measuring noncommutativity cannot be claimed as new.

## 7. What remains distinct only at the application level

One could still combine:

- target-conditioned interaction context;
- a residue intervention;
- a nonlocal hidden-state difference field;
- a fixed-backbone structural prior;
- categorical sequence-design output.

But after the exact identity above, that composition is not enough for a defensible architecture claim. It combines already occupied ingredients without an operator-level distinction that survives simplification.

A different application of a known perturbation field may still be useful, but usefulness and application novelty are not the architecture originality requested for this project.

## 8. Final V11 decision

- **Raw local V11 CIC:** REJECTED — can collapse to an ordinary masked target/structural adapter response.
- **V11b off-site CIC:** REJECTED — exact identity reduces it to an off-site target-conditioned finite-difference perturbation field.
- **Biological/model training:** NOT PERFORMED.
- **Dataset use:** NONE for the architecture rejection.
- **Original final holdout:** SEALED.
- **Novelty claim:** NONE.

This is exactly the desired fast-falsification behavior: an architecture that fails mathematical distinctness is killed before training rather than rescued with more layers or another benchmark.

## 9. Consequence for the next candidate

Do not pursue another WT/mutant hidden-difference field, local masked adapter, target residual, pairwise Potts correction, transport reparameterization, hard nuisance projection or generic order-defect wrapper.

The next architecture candidate must contain a constraint or internal computation that remains distinct after symbolic simplification. The strongest next search direction is to return to the project's original scientifically specific variable — **interface geometry** — but move the actual-vs-null comparison into the architecture itself rather than treating it only as a training/evaluation protocol.

A candidate along those lines must first be tested for collapse into ordinary centered message passing, graph contrastive learning or a standard control-variate subtraction before any model fit.
