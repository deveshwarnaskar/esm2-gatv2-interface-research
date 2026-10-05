# Exact-mechanism collision audit for V0 — 2026-10-05

Status: **V0 model-novelty path rejected before successor development training**.

This audit extends `SECOND_COLLISION_AUDIT_V0_20261005.md` after reading the RedNet thesis/method, released RedNet inference code, LOGICA method description, and prior ProteinMPNN pose-profile use. It does not alter or erase the frozen Dockground data, matched ProteinMPNN negative evidence, or PR #5/#6 results.

## 1. Algebraic collision inside V0

With `U_i(G)=log P_G(y_i)-log P0_i(y_i)` and the same binder-only `P0` under matched `G+` and `G-`, the V0 ranking quantity is exactly

`U_i(G+) - U_i(G-) = log P_G+(y_i) - log P_G-(y_i)`.

Therefore the primary counterfactual hinge does not identify an incremental contribution relative to `P0`; it is a per-residue contrast of conditional sequence likelihood across two structural contexts.

## 2. RedNet collision is stronger than the earlier broad audit recorded

Ziwei Xie's 2026 thesis (chapter 4, RedNet) defines one-sided fixed-backbone binder sequence design with target side-chain information. Its contrastive decoding uses

`(1+alpha) log p(s_t | s_<t, target_on, structure_on) - alpha log p(s_t | s_<t, target_off, structure_off)`

for on-target versus off-target design.

More importantly for the former V0 interpretation, RedNet derives a binding-oriented contrast using the bound complex versus the unbound binder:

`(1+alpha) log p(s_t | s_<t, target, x_bound) - alpha log p(s_t | s_<t, x_binder)`.

Its `ll_cd` score subtracts unbound-binder sequence log-likelihood from bound-complex sequence log-likelihood. This is already an explicit sequence-likelihood contrast intended to approximate the interaction contribution relative to binder stability. The released `sampling_utils.py` implements the generic logit contrast `(1+alpha)*on_logits - alpha*contrast_logits`.

Consequences:
- binder-only versus bound-complex sequence-likelihood difference is not a novel capability;
- target-conditioned binder redesign is not novel;
- contrastive sequence decoding between alternative target contexts is not novel;
- using the difference to reason about binding/selectivity is not novel.

RedNet does **not** establish, from the sources inspected here, training on physically matched wrong poses of the *same* target while all other variables are held fixed. That remains a distinction in experimental protocol, not enough by itself to rescue V0 architecture novelty.

Primary sources:
- RedNet preprint: https://doi.org/10.64898/2026.05.09.722041
- RedNet thesis: arXiv:2605.11189
- released code: https://github.com/zw2x/rednet_public

## 3. LOGICA collides with the logit-space contextual-training rationale

LOGICA (arXiv:2606.18703) performs contrastive learning directly through context-conditioned token log-likelihoods while preserving the pretrained model's native token head. Its compatibility score is an average contextual token log-likelihood, and matched contexts are trained to outrank mismatched contexts. The method retains token-level interpretation and context-conditioned generation.

Consequences:
- contrastive learning in token/logit space is not novel;
- preserving an existing likelihood head while adding contextual adapters is not novel;
- residue/token-level contextual likelihood as an interpretable matching signal is not novel;
- a target-identity mismatch/null is a standard contrastive-context control, not a novelty claim.

LOGICA does not use the same structural fixed-backbone binder-design setting as this project, but the objective-level overlap means V0 cannot claim novelty from moving the counterfactual supervision into amino-acid logit space.

Primary source: https://arxiv.org/abs/2606.18703

## 4. Pose compatibility from inverse-folding profiles is also prior art

Prior protein-cage design work used ProteinMPNN amino-acid probability profiles/sequence scores to help prioritize docked interface poses for experimental testing. This is not the same matched-pose causal protocol, but it means the broad proposition "inverse-folding sequence preferences can diagnose pose/interface quality" is not new.

Representative source: https://pmc.ncbi.nlm.nih.gov/articles/PMC11162342/

## 5. Revised claim boundary

The audit did **not** find an exact published method matching all of the following simultaneously:

1. fixed target identity and structure;
2. fixed binder backbone, binder sequence context, and design mask;
3. only the relative target-binder pose is changed;
4. `G-` is a physically credible, interface-matched alternative rather than an arbitrary transform;
5. response is measured at residue-level amino-acid sequence distributions;
6. evaluation is family separated and repeated across an independent decoy/pose source.

This surviving distinction is an **evaluation/benchmark intervention**, not a demonstrated novel model mechanism.

## 6. Decision

Do not run V0 as a candidate novel successor model. Preserve its code/config/cache as a diagnostic prototype only.

The next research question is reframed to:

> Do established complex inverse-folding / target-conditioned sequence-design systems encode a reproducible, residue-level preference for the correct relative target-binder pose when target identity, binder fold, binder sequence context, interface mask and coarse interface statistics are controlled, and does that behavior generalize across unseen families and independent decoy sources?

A robust failure or model-specific difference under this protocol could be a publishable empirical/benchmark finding. It is not automatically a new architecture claim.

Before any new trainable successor is proposed, first benchmark strong released methods under this intervention where technically possible (at minimum full ProteinMPNN plus a target-aware method such as RedNet), add a genuinely different decoy source, and perform a fresh literature collision search for pose-interventional inverse-folding benchmarks.

The original PR #5 validation and final holdout remain sealed.
