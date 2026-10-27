# V70 preregistered family-held-out inverse-graph contrast (2026-10-28)

Status: written BEFORE any V70 training, withheld-family scoring, or model selection. Original V65-V69 evidence and negative results remain unchanged. All publisher TEST remains authenticated-encrypted/sealed; do not upload, decrypt, inspect or use for model selection.

## Rationale
V65–V69 learned GATv2-style graph pathways and genuine signed corrections, but none surpassed the trained no-extra-graph baseline reproducibly on the repeatedly visited 128 DEVELOPMENT validation complexes. V69 signed correction gained only 3/4 seeds against base and had **negative mean −0.0168 percentage points**, losing to graph-shuffled control. Do not continue adjusting hyperparameters on that panel.

The user's "opposite direction" hypothesis is tested here **without training on the evaluation examples**. A sign flip inside a freely trainable projection often can be absorbed by the projection's trainable weights and is not itself a distinct architecture. Instead score a fixed **negative mixture of frozen graph vs frozen no-graph logits** on new *internal, family-disjoint* FIT-derived holdouts, alongside zero/positive mixtures. Crucially both models must be trained afresh **excluding those holdout families** (existing V65/V66 checkpoints already saw all FIT and cannot be used for this).

## Prespecified family holdouts within publisher TRAIN-derived FIT (935)
Separate existing publisher development VAL (128) remains absent from this diagnostic. Define two NOT-overlapping internal holdouts:

- Fold A: every FIT complex with connected-component `family == "2"`, exactly **189** complexes. Train on other **746** complexes, including large family 165.
- Fold B: **178** complexes across the following 22 connected-component family IDs:
  `519, 313, 4, 2268, 1633, 823, 779, 1572, 38, 1510, 758, 58, 1651, 798, 495, 747, 1061, 2014, 1072, 1978, 997, 1952`.
  These families are the deterministic SHA-256 order of all family groups other than "165" and "2", greedily accepted while total <=180, under salt `v70-internal-family-20261028:`. Train on other **757**.
- Fold A and B share training examples by necessity; report correlation/limits; they do not overlap evaluation examples. Neither is the untouched publisher final TEST.
- Fix seeds **11 and 23**. New models per fold × seed: **no-extra-graph** vs **local-frame GATv2**, i.e. 8 fits, each 4 epochs × fold-training size, identical original V68 hyperparameters and frozen pretrained ProteinMPNN-CMLM + ESM2 8M. No use of heldout labels in gradient updates. Recompute frozen CMLM features on all 935 for inference only; native antibody residues remain hidden from CMLM input.
- Same independent initial RNG seeding within each arm and seed. Exact FIT-only Kaggle files/hashes checked, no pretrained adapted checkpoint from the full 935 used here.
- If compute cap 3350 sec reached, preserve partial and mark incomplete; no success declaration.

## Inference and explicit reverse-direction intervention
After full fold-train checkpoints frozen, compute all **20 amino-acid logits** per binder residue on that fold's held-out families. `L0` denotes no-graph; `Lg` denotes learned GATv2. Evaluate the following **fixed, predeclared, no-refit** choices with the same native-label metrics (no validation-driven tuning):
- baseline `L0`;
- pure GATv2 `Lg`;
- positive half graph `L0 + 0.5(Lg-L0)`;
- negative half graph `L0 - 0.5(Lg-L0)`;
- uncertainty-gated positive half: positive half only on residues where the **frozen L0 max softmax probability < 0.7**; other positions receive L0;
- uncertainty-gated negative half: negative half only on those uncertain positions.
The last two are secondary controls; thresholds are **frozen before scoring** and do not use labels.

Primary evaluation: macro **per-complex interface native 20-AA recovery** at CA contact <10 Å, paired against L0 for all four fold×seed experiments; also macro full and contact negative log likelihood, family-block descriptive intervals and full per-example outputs, no best-seed cherry-picking.
- Define a credible **internal** improvement only if a single fixed recipe beats frozen no-graph on **both folds in both seeds (4/4 positive)** and has positive mean interface gain, with no >1.0 pp average degradation full-sequence. Any candidate not meeting this gate is a failure. Report every candidate, not just best.
- Because evaluation is internal FIT subsets (different from original V65/VAL and independent at family level within each fold) and pretraining contamination remains possible, even a positive result is **diagnostic, not publishable confirmation**. Only after model/recipe frozen may we consider retraining on all 935 FIT and one preregistered check on the previously used development VAL, and only with user authorization for final publisher TEST later.

## Evidence preservation
Code, manifest, data split IDs, exact Kaggle notebook and analysis script are committed **before GPU execution**; each fold's training checkpoints, all predictions/losses for all five alternatives, raw report and checksums committed after. All original negatives retained. No raw sequences, coordinates, publisher TEST, encryption key or credentials committed.
