# V69 preregistration — conservative signed graph correction (2026-10-28)

Status: protocol written **before any new V69 fitting/evaluation**. Scientific endpoint is retrospective native single-domain antibody sequence recovery using solved antibody–antigen complex geometry, NOT prospective binder affinity or new functional de novo binding.

## Fixed evidence being addressed

- The frozen pretrained ProteinMPNN-CMLM alone scores 47.714% interface native-AA recovery on the reserved 128 development-validation complexes; frozen ESM2 and trained *no-extra-graph* residual correction score 59.515% mean over seeds 11/23/37/51 (80.802% full sequence).
- V65, V66 and V68 graph-specific comparisons failed to beat that no-graph control, although graph heads fit original FIT complexes strongly; prior code bugs (noncontact-message bias, global Cartesian directions) were corrected. None of those negatives may be rewritten as positives.
- User asks whether moving the graph contribution in the "opposite direction" may improve performance. Simply negating an already learned graph signal is an out-of-distribution change, not a trained inverse architecture; the meaningful controlled hypothesis is a **small, learned, signed, optionally near-zero** graph correction around an already trained and *frozen* no-graph model. The gate is permitted to be negative, positive or approximately zero.

## Fixed architecture

- For each seed 11, 23, 37, 51 load its matching existing **V65 no-graph trained adapter** frozen, along with frozen pretrained ByProt ProteinMPNN-CMLM encoder/decoder and frozen ESM-2 8M.
- Compute and cache the frozen no-graph baseline's 20-class prediction scores for all 935 FIT structures (no native binder residues used as inputs). **Do not retrain/fine-tune the base or pretrained weights.**
- One new trainable module consumes the same CMLM-derived antigen/binder structural node embeddings and 12 Å interchain CA graph as V68: single-head dynamic GATv2 attention with **binder-local N/CA/C geometric direction**, 10 Å contact-mask loss weighting 3. Graph output **exactly zero at binder residues lacking 12 Å antigen edges**.
- Train a zero-initialized 20-class graph correction head to provide small residual score adjustments atop the **frozen** baseline. The trainable gate uses only the frozen baseline's prediction entropy, uncertainty/margin and the graph neighbor count; it outputs a signed tanh value and is multiplied by tanh-limited class corrections. Cap *each* correction at **0.50 logit**. The initial head output is zero, so untrained predictions equal the frozen no-graph baseline exactly. The correction can grow positive/negative or collapse to zero.
- To discourage fitting FIT-only identity artifacts, train loss = usual contact-weighted cross-entropy of combined score + **0.20 × mean squared additive score correction**, with AdamW learning rate 4e-4, weight decay 0.01, gradient norm clip 1.0. Only new graph/gate/head weights trained. Four epochs × 935 FIT structures; seeds 11,23,37,51; no hyperparameter search.
- Two equal-budget arms: **aligned target-node graph** versus **shuffled target-node graph**. Shuffled arm applies a deterministic target-node-embedding permutation per FIT example and seed while keeping the same edge topology and binder features; this destroys consistent antigen-feature-to-edge alignment without using native binder identity. Both arms have matching parameter counts, optimizer and steps. Graph-shuffled is a negative information-control, **not a physically valid mutation**.
- Track fraction/size/sign of nonzero learned gate contributions on FIT; neither sign alone nor a better FIT loss establishes utility.

## Integrity and execution plan

- Original FIT 935 examples, family split and contact mask as previously committed; no other train data. Per-model seed-specific frozen no-graph checkpoint SHA256 recorded.
- Use Kaggle GPU with only the private pinned **FIT-only** dataset attached and fail-closed input allowlist/hash. No internet, no VALIDATION or original publisher TEST mounted in training.
- Maximum GPU wall budget 3450 seconds, internal cap 3350 seconds. Four independent seeds × aligned/shuffled target controls = 8 new fits; checkpoint and report per run, preserving partial results if interrupted.
- Before GPU training: verify (1) baseline equality at initialization, (2) signed correction is bounded per element at 0.50 logits, (3) no-edge correction exactly zero, (4) gradients genuinely flow through graph attention and gate, (5) no native binder labels are used as inputs, (6) local SO(3) consistency, and (7) FIT-only input-mount gate rejects extra files.
- Freeze source, exact Kaggle notebook, checkpoint manifest template and VALIDATION evaluation script **before running**. Use previously reserved development VALIDATION only after training completes, in a **separate validation-only directory**, with no FIT inputs and without changing any weights.

## Frozen evaluation / decision

- The original 128 development-validation complexes have been repeatedly consulted for V65-V68, so V69 is **exploratory diagnostic, NOT independent confirmation**.
- Compare each aligned gated model against its corresponding pre-trained no-graph base (same seed) and matched target-node-shuffled model. Primary = macro interface native-AA recovery at 10 Å CA; secondary full-sequence native recovery, contact negative log likelihood, gate magnitude, 75-family cluster descriptive bootstrap intervals and per-complex paired results.
- Report **all four seeds** and negative controls; count positive seeds and report four-seed mean/SD. Success diagnostic requires aligned gated > frozen base and > shuffled control in **at least 3/4 seeds**, positive mean gains in both, and no large full-sequence degradation; otherwise record fail. A positive result on this reused panel must never be called independently validated, publishable, novel or de novo-binding success.
- Existing publisher original TEST partition remains sealed/encrypted and off GitHub/Kaggle, without testing or decrypting. All older branches/negative results preserved.
- If graph signals worsen predictions, preserve that result and stop this architecture rather than another adaptive hyperparameter search on the same VAL.
