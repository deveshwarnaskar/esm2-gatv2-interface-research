# V9 transport and partial-identification exact-mechanism audit — 2026-10-08

**Status: neither candidate is promoted as the project's novel architecture. Novelty claim: NONE. Original final holdout: SEALED.**

This checkpoint closes the two remaining mechanism ideas listed in `docs/V9_MECHANISM_FRONTIER_UPDATE_20261008.md` before another model fit. It does not change any V5–V9 frozen result, PR #5/#6, or historical/protected data.

## Candidate A — amino-acid-simplex transport / trust-region update

The proposed idea was to replace an unrestricted target logit correction with a constrained transport of the binder-only categorical distribution `P0` over the 20 amino acids, possibly using an amino-acid cost geometry and a transport budget.

### Mathematical equivalence boundary

For any strictly positive binder-only prior `P0(a)` and any strictly positive target categorical distribution `p(a)`, define

`u(a) = log p(a) - log P0(a)`.

Then exactly

`softmax(log P0 + u) = p`.

Therefore any interior categorical output produced by a deterministic transport layer is representable by the already-audited additive-residual architecture. A transport layer can restrict the reachable set or impose a different inductive bias, but it does **not** create a new output function class relative to an unrestricted `P0 + u` head.

The common KL/relative-entropy trust-region form is even more directly equivalent. For `tau > 0`,

`argmax_p <p,u> - tau KL(p || P0)`

has the closed-form solution

`p(a) proportional to P0(a) exp(u(a)/tau)`,

which is simply `softmax(log P0 + u/tau)`. Thus calling the residual an exponential tilt, posterior update, KL trust region or relative-entropy update does not create a new mechanism.

`results/v9_transport_partial_id_audit_20261008/equivalence.json` numerically verifies these identities across four frozen random seeds. Arbitrary target distributions were reconstructed to maximum absolute error `5.55e-17`; softmax gauge shifts changed probabilities by at most `8.33e-17`. The KL closed-form update beat every one of 10,000 nearby sampled simplex perturbations per seed under the frozen objective.

### Prior-art boundary

Probability-simplex dynamics are already used in protein/peptide sequence design. PepFlow (ICML 2024) represents residue identities as categorical distributions on the probability simplex and learns target-conditioned flows for receptor-specific peptide design, including fixed-backbone sequence design. Inverse FoldDir (2026) performs structure-conditioned inverse folding by iterative Dirichlet flow directly on the amino-acid probability simplex and supports soft residue priors. Protein design has also used relative entropy/KL objectives for many years, while modern alignment/guidance methods penalize divergence from pretrained sequence distributions.

The bounded search did **not** verify an exact published system whose defining mechanism is `ProteinMPNN P0 -> target-specific amino-acid optimal-transport trust region -> measured interaction supervision`. That absence is not enough. Given the reparameterization result above and the substantial simplex/flow/relative-entropy prior art, transport is at most a candidate regularizer or inductive bias unless a scientifically necessary consequence unique to its constraint is demonstrated.

**Verdict A: REJECT as the sole architecture novelty.** It may remain an optional regularizer in a later established architecture, not the contribution itself.

## Candidate B — partially identified / set-valued residue preference

The motivation was scientifically valid: the V7/V8 IntAct supervision is qualitative direction/sign information, so it should not be silently interpreted as a calibrated absolute 20-AA probability distribution.

### Identification result

The same residue-preference ordering can correspond to arbitrarily different normalized categorical distributions. In the frozen numerical check, positive rescalings of one utility direction preserve its amino-acid ordering while changing probability concentration, entropy and total-variation distance. Consequently, sign/rank supervision alone does not identify the temperature/scale of a unique 20-AA distribution.

A set of distributions compatible with observed inequalities is therefore a more honest statistical object than pretending the ordinal data determine calibrated probabilities. But this is an **output/uncertainty contract**, not automatically a novel sequence architecture.

### Prior-art boundary

Set-valued uncertainty and confidence sets are already established in protein design. Fannjiang et al. (PNAS 2022) construct finite-sample-valid conformal confidence sets for predictions on designed proteins under feedback covariate shift. Preference learning and partial identification are mature statistical areas more broadly. Recent protein design work also explicitly handles uncertain pairwise preferences and multiobjective uncertainty.

No exact prior was verified for a `20-AA credal residue distribution constrained by same-mutation cross-partner signs and intersected with a binder-only inverse-folding prior`. Again, that does not establish novelty. The current proposal is better viewed as a rigorous uncertainty/reporting layer around an otherwise existing predictor than as the central neural architecture.

It also does not meet the project's final desired output by itself: the user ultimately wants concrete normalized 20-AA sequence-design probabilities and sequences. Choosing one member of a compatible set requires an additional calibration/prior/decision rule, and that rule reintroduces the architecture question rather than solving it.

**Verdict B: REJECT as the sole architecture novelty; RETAIN as a principled calibration/uncertainty requirement for ordinal datasets.**

## Combined consequence

The architecture search has now rejected, rather than merely renamed:

- unrestricted target residuals;
- generic quality/interaction decomposition;
- hard nuisance projection;
- independent target-score differences as novelty;
- joint swapped-pair target-switch networks;
- multi-context/set encoders as a broad claim;
- ProteinMPNN + property guidance/KL alignment;
- generic probability-simplex/transport reformulations;
- set-valued ordinal uncertainty as a standalone architecture.

This is a stronger negative result than “no identical acronym found.” The remaining difficulty is now clear: much of the obvious mathematical freedom either collapses to the original additive-logit family or is already occupied by modern target-conditioned generation, interaction prediction, multimodal DMS modeling and generative alignment.

## What remains scientifically useful

1. **IntAct family-separated sign-reversal benchmark:** a real project contribution candidate as an evaluation resource/protocol, not proven architecture novelty.
2. **PDZ measured-quality stress tests:** concrete evidence that target contrasts can remain entangled with measured abundance and that hard deletion can change residue decisions.
3. **Ordinal calibration discipline:** categorical sign labels must not be advertised as calibrated 20-AA probabilities without an explicit observation/calibration model.
4. **Binder-only structural prior:** ProteinMPNN remains a sensible engineering prior, but not novelty.

## Next architecture-search direction

Do not run another renamed target head. The next search must begin from a scientifically distinct operator with an observable consequence that is not reducible to an unrestricted additive residual.

The most defensible next question is whether **context-dependent interaction effects require a higher-order sequence object than independent per-position logits** while preserving a fixed binder backbone — for example, a target-conditioned *coupling/change field over pairs of design positions* whose contribution is experimentally identifiable from combinatorial measurements and whose marginal single-site predictions reduce correctly to the established baselines.

This direction is only a search target, not a candidate yet. Pairwise/Potts/epistasis modeling, graph sequence design and higher-order DMS models are heavily established, so the immediate next step is an exact joint-mechanism collision audit before any implementation. If the exact audit shows that target-conditioned pairwise couplings for sequence design are already occupied, reject the route without training and continue narrowing.
