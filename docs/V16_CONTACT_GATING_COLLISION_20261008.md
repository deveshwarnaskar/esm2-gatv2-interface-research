# V16 close collision: ConTact double-gated antigen injection — 2026-10-08

**Status: DO_NOT_PROMOTE_V16_AS_HEADLINE_ARCHITECTURE_NOVELTY. Production implementation remains valid as a controlled baseline/hypothesis. No biological V16 fit was run. Protected data remain SEALED.**

## Primary close collision

A full-method comparison with **ConTact: Contact-First Antibody CDR Design via Explicit Interface Reasoning** (Ahmed et al., 2026; arXiv `2605.21600`; OpenReview `c36TRdJayj`) exposes a closer architectural precedent than the earlier broad target-aware citations.

ConTact explicitly performs contact-gated antigen feature injection into the sequence-design representation. For CDR position `i`, the paper defines a learned gate and contact-confidence multiplier and injects antigen information as

`h_enriched_i = h_cdr_i + g_i * c_hat_i * MLP_proj(h_local_i)`.

The paper describes this as **double gating (learned gate x contact confidence)** and retains the original CDR representation through the residual path. Its final sequence head therefore receives antigen information whose magnitude is modulated by an externally computed/predicted context-confidence signal.

## Relation to V16

V16 uses

`h'_i = h_i + tanh(g_base) * delta_i + tanh(g_evidence) * rho_i * delta_i`,

where `rho_i` is a matched-registration interaction statistic rather than a supervised contact probability.

The exact confidence source is different and V16 also retains a separately gated ordinary GATv2 target path. Nevertheless, the architectural pattern **learned gate x context-specific confidence x target-derived message injected through a residual into a sequence-design representation** is already clearly occupied by ConTact.

Therefore V16 must not claim novelty from:

- confidence-gated target/antigen information injection;
- a learned gate multiplied by a context confidence/evidence scalar;
- preserving a base representation while selectively adding target context; or
- using such gating to combat target/antigen blindness.

The V16 registration statistic remains a distinct diagnostic construction, but moving an established interaction statistic into an already-established double-gated residual pattern is not a strong enough basis for the project's desired headline architecture claim.

## Decision

Do **not** spend the remaining architecture-search budget fitting V16 as the main novelty candidate. Preserve its implementation and algebraic tests as a useful baseline because it cleanly demonstrates a registration-derived confidence gate with an exact raw fallback.

The successor must make the registration counterfactual itself a **vector-valued internal computation**, not merely a scalar confidence multiplied into a conventional target message. This avoids reducing the proposed contribution to another confidence-gated injection architecture.

## Next architectural boundary

The next candidate should test a local **swap-contrast residual**. For each pair of observed target-feature/geometry assignments, use the same shared compatibility representation to compute the discrete mixed difference between the observed assignment and the pairwise-swapped assignment. Aggregate those vector-valued swap contrasts as a separately gated residual while retaining the ordinary GATv2 path.

Mixed finite differences / quadrilateral interaction operators are generic prior art and cannot be claimed as new. The only potentially distinct composition would be their use as an internal target-interface sequence-design residual with exact swap antisymmetry and an intact ordinary fallback path. That composition needs its own collision audit before any fit.
