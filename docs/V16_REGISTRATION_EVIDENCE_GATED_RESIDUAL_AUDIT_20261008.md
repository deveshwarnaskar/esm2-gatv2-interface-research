# V16 registration-evidence gated residual — architecture audit — 2026-10-08

**Status: PLAUSIBLE_COMPOSITION_CANDIDATE. Novelty claim: NONE. No biological fit performed. Original validation/final holdout and V8 confirmation remain SEALED. V12-V15 negative/rejection checkpoints remain binding.**

## Why V16

The architecture search now has a consistent failure pattern. V12 and V14 forced the target-dependent correction itself to be a purified registration interaction and the useful signal nearly vanished. V15 tried to preserve ordinary values while using only the purified interaction to route attention, but an exact pre-fit check proved that every two-edge neighbourhood collapses to uniform routing after diagonal softmax.

V16 therefore makes one minimal change: **retain the complete ordinary GATv2 target-to-binder path as an independently gated base path, and use matched-registration interaction evidence only as a context-dependent modulation of a second residual path.** The new path can be switched off without disabling the ordinary adapter.

## Computation

For one receiving binder residue `i`, use the same shared GATv2 compatibility/value machinery as the ordinary adapter. For target feature `t_j` and fixed geometry slot `g_k`, form

`S_i[j,k] = w_s^T LeakyReLU(W_q h_i + W_t t_j + W_g g_k)`.

The ordinary observed-edge routing scores are the diagonal `s_j = S_i[j,j]`, with

`alpha_j = softmax_j(s_j)`,

`v_j = W_v t_j + W_ev g_j`,

`delta_i = W_o sum_j alpha_j v_j`.

Separately double-center the full local score matrix:

`C_i = H_t S_i H_g`.

Define the observed-assignment interaction statistic

`e_i = mean_j C_i[j,j]`.

Normalize it only by the magnitude of the same centered interaction table:

`rho_i = tanh(e_i / (1 + sqrt(mean(C_i^2))))`.

This is the pre-fit amended normalization recorded in `V16_EVIDENCE_NORMALIZATION_AMENDMENT_20261008.md`; it preserves weak-interaction magnitude instead of collapsing every nonzero two-edge interaction to nearly the same normalized strength.

The V16 update is

`h_i' = h_i + tanh(g_base) * delta_i + tanh(g_evidence) * rho_i * delta_i`.

Both scalar gates start at zero. The base and evidence paths share the same ordinary message `delta_i`; V16 adds no second message network.

## Exact null and recovery properties

1. If the local compatibility matrix contains only constant + target-only + geometry-only terms, `C_i=0`, hence `rho_i=0`. The evidence path vanishes exactly while the ordinary GATv2 base path remains available.
2. For a one-edge neighbourhood, centering gives zero interaction evidence, so V16 reduces to its ordinary base path rather than becoming structurally dead.
3. For two edges, `C=[[d,-d],[-d,d]]`. Unlike V15, V16 does not softmax the equal diagonal entries. Instead `e=d`, and swapping the two target rows changes the sign of `e` and therefore the sign of `rho`.
4. Setting `g_evidence=0` recovers the ordinary gated GATv2 architecture exactly. Thus the candidate does not force the model to sacrifice the baseline function in order to expose the new mechanism.
5. At initialization `g_base=g_evidence=0`, so the frozen ESM-2 path is recovered exactly.
6. The two gates receive separate first-step derivatives: the evidence gate derivative is proportional to `rho_i * delta_i`, while the base gate derivative is proportional to `delta_i`.
7. Full local score construction remains `O(M^2)` and the rest is linear in the neighbourhood size.

## Matched attribution control

The closest control should use exactly the same two scalar gates and all the same GATv2 weights, but replace the sample-dependent `rho_i` in the second path by the constant `1`:

`h_i^control = h_i + tanh(g_base) delta_i + tanh(g_evidence) delta_i`.

This gives both arms identical trainable parameter names and counts. The control has the same extra scalar capacity but no registration-conditioned gain. A second ordinary one-gate GATv2 reference can be reported for historical continuity, but the two-gate constant control is the primary attribution baseline.

## Prior-art boundary

Generic ingredients are heavily occupied and are **not** novelty claims:

- GAT/GATv2 and residual adapters;
- context-dependent or gated residual pathways;
- adaptive/dynamic temperature or attention scaling;
- counterfactual evidence gating;
- double centering / ANOVA interaction purification;
- target-conditioned protein design;
- geometry-conditioned protein interactions.

Close non-identical collisions include AgForce (2026), which uses gated bottlenecks and cross-attention specifically to force antigen dependence; GAUGE (2026), which maps counterfactual evidence into adaptive gates/attention bias in multimodal classification; and broad dynamic/adaptive attention-temperature mechanisms. In protein modeling, geometry-conditioned cross-attention and interaction maps are also established. These sources prevent any claim that gating, counterfactual modulation, or dynamic attention control is new.

A bounded search has not located an inspected protein **sequence-design** architecture with the exact internal composition: an ordinary target-to-binder GATv2 residual retained intact, plus a separately gated copy of that same residual whose sample-specific gain is the normalized observed-vs-marginal interaction statistic of a matched target-feature x geometry registration table.

That bounded absence is not global novelty proof. V16 is only a composition hypothesis until usefulness and independent-family evidence exist.

## Why this candidate is preferable to V12-V15

V16 is deliberately less destructive. It never requires all target information to pass through the purified interaction statistic. If the registration statistic is unhelpful, the architecture can set `g_evidence` to zero and behave as the ordinary adapter. If it is useful, it can alter the strength and sign of the same target message in a context-dependent way. This directly addresses the signal-starvation pattern of V12/V14 and the two-edge routing blindness of V15.

## Fast falsification gate

Before production fitting, verify synthetically that:

- additive/no-interaction compatibility gives `rho=0` and exact base-path recovery;
- one-edge neighbourhoods give `rho=0` without killing the ordinary message;
- a two-edge interaction gives nonzero evidence and row swap flips its sign;
- candidate mode can exactly recover raw GATv2 by zeroing the evidence gate;
- candidate and constant-control modes have identical parameter sets;
- both gates receive first-step gradients on an interaction witness;
- joint edge reordering is invariant;
- normalized evidence is finite and bounded after `tanh`.

Only after these pass should production implementation be frozen. No protected data may be opened for this gate.
