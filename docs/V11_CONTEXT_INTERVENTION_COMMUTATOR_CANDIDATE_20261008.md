# V11 context–intervention commutator candidate — 2026-10-08

**Status: architecture CANDIDATE, not a novelty claim. No biological/model fit performed. Original final holdout remains SEALED. PR #5/#6 and all negative checkpoints remain untouched.**

This checkpoint deliberately changes the search strategy. V8 failed because a richer joint pair scorer did not beat the independent scorer. V9 then rejected hard nuisance deletion, transport/simplex reformulations, set-valued outputs as standalone architecture, and target-conditioned pairwise Potts expansion. The next candidate therefore must differ by a specific internal operator constraint, not by adding another head.

## Candidate in one sentence

Define the target-specific sequence correction by the **failure of a target-conditioned representation update to commute with a residue intervention** inside an otherwise frozen sequence model.

The intended consequence is strict: if target conditioning and the residue intervention are exchangeable, the target-specific correction is exactly zero. An unrestricted additive target head does not satisfy that null by construction.

## Computational object

Let:

- `x` be the binder sequence;
- `B` be the fixed binder backbone;
- `T` be the interaction context/target;
- `F` be a frozen protein sequence model such as ESM-2;
- `h = F(x)` be a hidden representation;
- `M_i` be a fixed representation intervention at design position `i` (mask/replacement/projection defined in the same hidden-state space);
- `A_T` be a target-conditioned adapter generated from an interaction-context encoder and acting on the same hidden representation;
- `P0(. | B)` be a binder-only structural prior such as official ProteinMPNN.

Define the finite order defect

`C_i(T,h) = A_T(M_i(h)) - M_i(A_T(h))`.

This is a finite composition commutator/commutator defect. For nonlinear `A_T`, it is not being claimed to be a Lie bracket.

A residue-level correction can then be read out as

`r_i(T) = W C_i(T,h)`

and the categorical design distribution may retain the binder-only structural prior:

`p_i(a | B,T,x) ∝ P0_i(a | B) exp(alpha * r_i(T,a))`.

The exponential-tilt form is **not** the novelty: V9 already proved that unrestricted logit tilting is only a reparameterization. The only candidate mechanism here is the order-defect constraint that determines `r_i`.

## Why this is not the failed V8 idea

V8 compared two output-level partner scoring constructions. Its joint scorer saw both contexts together and failed the frozen development comparison.

V11 instead changes the internal definition of the context correction. It does not say “use a bigger joint head.” It says that context-specific residue evidence is the part of the frozen representation dynamics that is sensitive to the order of (1) residue intervention and (2) context-conditioned adaptation.

V8 remains negative and is not reopened.

## Exact algebraic nulls

### 1. Commutation null

If

`A_T ∘ M_i = M_i ∘ A_T`,

then

`C_i(T,h) = 0`

for every `h`, hence the V11 correction is exactly zero before any softmax.

### 2. No-context-difference null

If two contexts induce the same adapter, `A_T1 = A_T0`, then

`C_i(T1,h) - C_i(T0,h) = 0`.

Thus a same-residue comparison cannot change merely because two context identifiers are different; their induced operators must differ.

### 3. Swap sign

For the same two operators,

`A_T(M_i(h)) - M_i(A_T(h)) = -[M_i(A_T(h)) - A_T(M_i(h))]`.

This is a deterministic algebraic property, not a learned label convention.

### 4. Frozen-base preservation

The candidate does not require updating ESM-2 weights. The base sequence representation and binder-only structural prior can remain frozen; only the context encoder/adapter and readout need training if the candidate advances.

## Mathematical distinctness from an unrestricted residual

V11 is **not** a larger output function class than an unrestricted residual head. Any particular commutator-derived logit vector can also be represented by a sufficiently flexible free residual.

The distinction is a strict inductive constraint:

- a free residual can be nonzero even when `A_T` and `M_i` commute;
- the V11 correction is forced to zero in that regime.

Therefore the candidate is not justified by “more expressivity.” It is justified only if the commutation null is scientifically useful: target-specific sequence correction should appear only where the target-conditioned representation update interacts nontrivially with the residue intervention.

That is a falsifiable architecture statement.

## Bounded prior-art audit completed before fitting

The following collisions are explicit and remain in force:

- **LM-Design (ICML 2023):** inserts a lightweight structural adapter into a frozen/pretrained protein language model for inverse folding. Therefore “adapter inside a pLM” is not new.
- **PocketGen (Nature Machine Intelligence 2024/2025):** uses a structural adapter with sequence–structure cross-attention while the pLM is frozen. Therefore “frozen pLM + cross-modal structural adapter” is not new.
- **AAMFM / antigen-conditioned antibody models (2026):** inject target/antigen structure through cross-modal adapters. Therefore target-conditioned adapters are not new.
- **the original CIGAT direction in this repository:** already inserted target-to-binder graph information inside frozen ESM-2. V11 cannot claim internal target injection itself as novelty.
- **PepMirror / AFI-EPT (2026):** uses a feature called a commutator in a geometric axial-vector construction. That is a different algebraic object (a geometric vector feature), so the word `commutator` itself cannot be used as evidence of novelty.
- **Feed-Forward Steering in Transformer Residual Dynamics (2026):** studies an attention–FFN commutator defect in transformers.
- **The Geometry of Sequential Learning (ICML 2026)** and **Commutator Memory (2026):** use Lie-bracket/commutator ideas for order-dependent training updates.

The generic mathematical idea of a commutator is therefore obviously prior art.

### What the bounded search did not find

Searches over protein sequence design, inverse folding, protein language models, adapters, masking/interventions and commutator/order-sensitive operators did **not** locate an inspected protein-design method whose residue-design correction is explicitly defined as

`target-conditioned adapter after residue intervention - residue intervention after target-conditioned adapter`

and then used to alter a fixed-backbone categorical sequence prior.

This is only a bounded-search result, not proof of universal historical absence.

## Candidate originality statement allowed at this checkpoint

The strongest defensible wording is:

> V11 is a **plausibly original architecture composition relative to the protein-design mechanisms inspected so far**, because its defining correction is an operator-order defect between context adaptation and residue intervention, with an exact commutation null. Generic adapters, masked protein language models, target conditioning, additive logit corrections and commutator mathematics are all prior art.

Do **not** yet write “first,” “unique,” or “proved novel.”

## Why this candidate is scientifically better motivated than another target head

A standard target head asks whether a representation can predict a context-dependent outcome. It can use any correlation available in the context embedding.

V11 asks a narrower question: **does adding the context change the effect of intervening on this residue representation?**

That is closer to the project’s measured same-change/different-context signal. The correction vanishes if the two operations are exchangeable, so the architecture cannot create context correction from a purely separable path.

This still does not prove that the learned order defect corresponds to a causal physical interaction; empirical validation would be required for that stronger interpretation.

## Cheap pre-training gate

Before touching any biological benchmark, the candidate must pass a purely mathematical implementation sanity check:

1. commuting adapter/intervention -> zero defect;
2. noncommuting context adapter -> nonzero defect;
3. exchanging composition order -> exact sign reversal;
4. identical context adapters -> zero context contrast;
5. an unrestricted residual can violate the commutation null, demonstrating the constraint is real rather than notation.

`scripts/research_audit/verify_v11_context_intervention_commutator.py` implements this gate without ESM-2, ProteinMPNN, or biological labels.

## If the mathematical gate passes

The next step is **still not a full model training run**. First inspect full text/code for the closest structural-adapter and intervention/order-sensitive methods, especially LM-Design, PocketGen, AAMFM, masked-adapter/test-time protein models, and 2026 transformer commutator work.

Only if no exact collision appears should we freeze a tiny diagnostic comparing:

- the existing independent context scorer;
- the same parameter budget with a free residual;
- the V11 commutator-constrained correction.

That later experiment would test usefulness, not originality.

## Current decision

V11 is the first candidate after the V8–V10 rejections that is not merely a renamed output head, transport rule, uncertainty wrapper, or pairwise Potts expansion.

**Architecture status: `PLAUSIBLE_ORIGINALITY_CANDIDATE`, not established novelty.**

No dataset was required to reach this checkpoint. No model has been trained. No prior negative result has been rewritten, and the protected final holdout remains sealed.
