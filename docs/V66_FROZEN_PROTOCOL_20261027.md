# V66 pre-registered no-neighbor graph-message correction (October 27, 2026)

**Status at creation: protocol ONLY, before any V66 model training or V66 validation scores.**

## Hypothesis and known failure

V65's GATv2-style attention **was trained** but did not outperform mean aggregation reliably and fell below the no-graph control (four new seeds). A FIT-only code audit found a confounder: the output `LayerNorm(Linear(message))` can be nonzero even if `message` is zero because the Linear layer has learned bias. Thus binder residues with **zero antigen graph neighbors** still get a learned graph-branch feature. This is documented as an implementation issue, **not a proven causal explanation**.

V66 changes exactly one graph behavior: after output projection and layer normalization, multiply each binder residue's graph feature by an indicator that it has **at least one edge** (and retain the original all-no-edge early-return behavior). This must be applied **identically** to attention-scored GATv2 and mean graph. This is a *graph branch* zero mask, not a forced zero on the rest of the model's native binder-structure features.

## Frozen arm definitions and anti-leakage

- FIT: original SAbDab2 0.3.0 development FIT 935; training notebook has exactly one private FIT dataset mounted; verify pinned SHA-256 of every file and reject all extra mounts. No VALIDATION or publisher TEST data in training.
- VALIDATION: original reserved 128 complexes; separate local-only frozen-checkpoint evaluation, **never gradients or optimizer updates**, no FIT or publisher TEST mounted. Its panel has previously been inspected during V65; therefore V66 results are **exploratory diagnostic on reused development data**, not a new independent confirmatory test.
- Publisher final TEST remains authenticated-encrypted and sealed, never opened, uploaded or evaluated. Original PR #5/#6 and all prior V65 failures preserved.
- Exact predefined new training runs: seeds **11,23,37,51**, GATv2 and uniform mean graph (2 x 4 = **8 additional runs**). Compare post-run each against **existing saved V65 no-graph control of the SAME seed** (zero-message branch unchanged). Also compare each to corresponding original V65 GATv2/mean checkpoints, using identical evaluation.
- Freeze pretrained **official CMLM encoder+decoder** and **ESM2-t6-8M**. Only randomly initialized graph/structure adapter and correction head learn. Initial binder sequence derived from CMLM with all native binder identities masked, antigen sequence and solved native backbone provided to CMLM. Do **not** claim prospective RFdiffusion binder validity or binding-affinity improvement.
- Exact V65 fit schedule preserved: 4 complete epochs per run, 935 examples per epoch; seed-specific FIT shuffle seed+epoch; optimizer AdamW LR 0.0004 weight decay 0.01; FIT CA contact supervision (<10 Å) at weight 3; interchain edges CA <12 Å, max antigen crop 192 residues; masked native sequence-recovery task. CUDA/T4 desired, 3,350-second internal maximum; no extra training if job completes earlier.
- Same trainable parameter architecture and initialization as V65 for each seed. Record all fit steps, losses, checkpoint SHA, duration, GPU, software versions; record the no-neighbor masking tests and attention-gradient tests.
- **No adaptive epoch/hyperparameter/architecture search** or post-hoc best-seed selection after validation. No new multi-epoch schedule without a new written protocol.

## Unit and data-integrity tests required BEFORE training

1. A synthetic target–binder graph where at least one binder position has no edges: graph output is **bitwise zero** on every isolated position for BOTH V66 GATv2 and mean, even if Linear and LayerNorm have nonzero bias. Contact positions may be nonzero.
2. A synthetic graph with zero edges everywhere: all graph outputs zero, and do not crash.
3. A synthetic graph with at least one binder receiving **multiple** antigen neighbor edges: nonzero finite gradients reach graph attention query, key and scoring parameters after backward (a single neighbor would make attention-softmax invariant to scores).
4. Real FIT-only sample with real saved V65 checkpoint demonstrating the old noncontact defect, plus V66 model with identical checkpoint state showing zero isolated positions. No validation structures or TEST involved in testing.
5. Frozen pretrained model smoke on a FIT complex yields finite logits and fit loss for both arms.
6. Full notebook retains the already-verified FIT-only mount hash/file allowlist. No extra data attached.

## Frozen evaluation

Primary: mean over 128 validation complexes of percent native amino-acid recovery for interface/contact residues (CA <10 Å). Report all seeds separately.

Contrasts predeclared:
- V66 GATv2 minus V66 mean (new attention value).
- V66 GATv2 minus original matched-seed V65 no-graph.
- V66 mean minus V65 no-graph.
- V66 GATv2 minus original V65 GATv2 (isolated-message correction effect).
- V66 mean minus original V65 mean.

Secondary: full native-sequence recovery, interface log-loss, contact/noncontact residual effects, family-blocked bootstrap intervals (descriptive; family panel has been reused), parameter-count comparison. Note seed 7 historical exploration is not an independent confirmatory seed.

Success criterion for **the defect-repair diagnostic**: no-neighbor property unit tests pass and all planned checkpoints are obtained. Separately, call V66's attention **a tentative beneficial mechanism only if** GATv2 exceeds mean AND the matched no-graph on at least **3/4** seeds with positive averaged gains on the same metrics; otherwise mark attention-specific gate FAILED. Either outcome remains exploratory because panel is reused.

## Required provenance

Commit this protocol, actual source code, exact Kaggle notebook and evaluator BEFORE running. After runtime, commit successes/failures, checkpoints, logs, SHA256s, all individual protein-level metrics. Never overwrite original V65 evidence. Do not merge into main automatically.
