# V74 validation-only component comparison — 2026-10-28

Status: protocol before new inference, no training or publisher TEST access.

Same previously viewed 128 SAbDab2 development-VALIDATION structures, not independent confirmation. Existing V65–V73 records and all negative outcomes are preserved. Original FIT and publisher final TEST are absent from evaluation directory. No gradients, optimizer, model updates, score calibration or threshold selection on validation.

Additional frozen reference methods:
- ProteinMPNN-CMLM alone: pretrained encoder-decoder with full antigen native sequence, native solved complex 4-atom coordinates, and all binder sequence tokens masked, returning per-position 20-AA log scores. Expected to reproduce saved V65 baseline.
- ESM2 standalone all-masked: official frozen ESM2-t6-8M with all binder positions masked, only known binder length (no antigen, coordinates or binder AA). This is a context-free **weak and non-comparable** standalone diagnostic; NOT ESM2's optimal performance with known protein sequences.
- CMLM-guided ESM2 masked contextual rescoring: use CMLM argmax guesses as all binder identities, then mask each scored position in one of five disjoint modulo-5 masking groups. For each masked group, ESM2 predicts 20 amino acid log probabilities, with nonmasked positions occupied by CMLM guesses, never native binder identities. Not standalone ESM2 because guesses came from CMLM. Five forward passes per complex.
- Frozen CMLM + frozen ESM2 (no trainable correction/head): fixed 50/50 average of per-AA normalized log scores from CMLM and CMLM-guided masked ESM2. The coefficient 0.5 is frozen before scoring; do not try other weights on the repeatedly visited panel.

Use exactly same native 20AA recovery, 10Å CA contact and per-complex macro metrics as previous results. Native binder AA used ONLY for post-hoc scoring, NEVER model input.

Already evaluated on same validation set: pretrained CMLM, V65 no-graph trained structural correction with frozen ESM2 and CMLM, mean graph, V65/66/68 GATv2, V69 signed graph and V72 two- and four-seed no-graph ensembles and final selective GATv2. Display all separately, with number of seeds and historical baseline. No new training.

Unavailable matched architectures: pretrained ESM2 + trained correction without CMLM, or CMLM + FIT-trained correction head with ESM2 removed. These would require new training on FIT and could not be measured fairly by disabling a frozen module in an already-trained head. Do not fabricate accuracies. ESM2-only all-masked is an intentionally weak reference, not a fair antigen-conditioned inverse-folding benchmark.

Commit protocol and exact script before scoring. Store all 128 per-complex scores, hashes, source code, cross-version matrix, error notes. Publisher TEST remains encrypted, sealed and unused. No de novo affinity or paper novelty claim.
