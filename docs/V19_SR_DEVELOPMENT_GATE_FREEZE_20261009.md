# V19-SR development capability gate freeze — 2026-10-09

**Status: FROZEN BEFORE V19-SR DEVELOPMENT SCORES. Novelty claim: NONE. V8 confirmation and original final holdout remain SEALED.**

## Question

Does the V19-SR normalized 20-amino-acid residual retain the already-demonstrated partner-specific IntAct sign-reversal signal while imposing the exact output form needed for later sequence design, and does it outperform the frozen V8 independent-partner scalar baseline on the same leakage-controlled development partition?

This is a capability gate, not a de novo binder validation and not a novelty proof.

## Frozen data

Reuse without alteration:

- `results/v8_relational_target_switch_20261008/split_manifest.json`;
- `results/v8_relational_target_switch_20261008/esm2_embeddings.npz`;
- `results/v8_relational_target_switch_20261008/esm2_embeddings_metadata.json`.

Use train and development rows only. The V8 confirmation partition must not be scored by this gate.

## Frozen baseline B

Reproduce the V8 independent-partner scorer exactly: the original context includes global protein, local site/window, WT one-hot, mutant one-hot and position; each partner is scored independently; the pair logit is `f(P,m,T1)-f(P,m,T0)`.

Training constants remain V8's: seeds `7,17,27`, AdamW, learning rate `1e-3`, weight decay `1e-3`, maximum `500` epochs, patience `60`, development early stopping by equal-component macro log loss.

## V19-SR arm D

The V19-SR encoder receives global protein, local site/window, WT one-hot and position, but **not mutant identity as an encoder feature**. A shared partner-conditioned head emits one 20-AA residual vector `r(a|P,site,WT,T)`. Hidden width is 32, giving 42,324 trainable parameters, versus 42,337 for frozen V8-B.

For each partner, form `log p_residual(a|T)=log_softmax(r(a|T))`. The mutation log-odds contribution is

`delta(T) = log p_residual(mut|T) - log p_residual(WT|T)`.

The binary pair logit is

`S_SR = delta(T1) - delta(T0)`.

Because the softmax partition cancels within each mutation log-odds and target-independent base/quality terms cancel across the same mutation's two partner contexts, this is exactly the sign-reversal-identifiable partner-specific quantity from the V19-SR derivation. No auxiliary classifier is allowed.

## Sanity controls

Before fitting, assert numerically that:

1. each residual distribution normalizes to one;
2. adding any scalar to all 20 residual logits for a partner leaves `S_SR` unchanged;
3. adding the same amino-acid-specific vector to both partner residuals leaves `S_SR` unchanged;
4. swapping partner order negates `S_SR` exactly;
5. parameter counts are within 2% of V8-B.

## Primary metric and decision

Primary metric is the same V8 equal-connected-component macro binary log loss on development, seed-averaged.

V19-SR passes the development gate only if both hold:

1. seed-averaged `D - B` macro log loss is < 0; and
2. the paired connected-component bootstrap 95% interval for `D - B` is entirely below zero.

Bootstrap: 10,000 deterministic resamples, seed `20261008`, identical component-level procedure to V8.

If either condition fails, reject V19-SR under this frozen sequence-only capability gate and do not open V8 confirmation. If both pass, preserve the result and freeze a separate confirmation protocol before any confirmation scoring.

No architecture width, input set, loss, seed, patience, metric, split, or threshold may be changed after development scores are observed and called the same gate.
