# Model card: raw-calibration sequence-anchored sibling transfer

**Research checkpoint. Novelty claim: NONE. Cross-family superiority gate: FAIL.**

## Intended scientific use

Predict and rank unmeasured single-mutant assay scores for a new interaction partner when complete landscapes for multiple sibling partners and a small measured calibration panel are available. The implemented operator is V36's weighted source-landscape average; its frozen hyperparameters are selected using inner training-partner validation. This is an algorithmic transfer component, with no newly trained ESM/GAT neural network.

## Inputs and outputs

Inputs: source-by-mutation measured score matrix, calibration mutation indices, the new partner's calibration values, normalized source/new-partner sequence distances, positive tau, nonnegative beta. Output: complete predicted score vector and normalized nonnegative source weights. Target query outcomes are not accepted by the reusable API.

Weight equation: `w_s ∝ exp(-raw_support_MSE_s/tau - beta*d_seq_s)`. The raw MSE includes calibration mean mismatch. It is not the centered V25/V26 distance. Source weights sum to one. These are probabilities over source siblings, not over amino-acid identities.

## Evidence and data

- JUN: positive retrospective matched sequence ablation, +0.018094 mean rank correlation, 95% paired partner CI [0.012327,0.024028], 40/52 wins; original V36 predictions independently reproduced.
- SH3: new pre-scoring frozen raw-operator stress test on reused development data and independently pinned metadata. SACT_RAW 0.769551, matched sequence-free 0.770513, strong original selector 0.766110.
- Sequence increment on SH3: −0.000962, partner CI [−0.004694,0.001307]. Strong-baseline increment: +0.003441, CI [−0.002632,0.009092]. Both frozen superiority CI gates fail.
- All prior Hsp90, KRAS and other negative checkpoints remain preserved; a subset of individual results cannot establish universal superiority.

SH3 source is a yeast interaction functional assay (`dF`), pinned to the author repository commit. Protein sequence metadata here are committed canonical UniProt records with entry/sequence versions and hashes. The original untracked TSV cannot be verified byte for byte, so this is explicitly not completion of that source-identical replication protocol.

## Limits on claims

This component requires experimentally measured sibling landscapes and sparse new-partner measurements. It does not provide zero-measurement design of arbitrary protein binders. A 19-non-WT mutation ranking benchmark does not validate a normalized 20-AA design distribution or experimental de-novo binder success. The design-distribution coupling remains unvalidated and is not silently supplied by applying softmax to assay scores.

Partner sequence edit distance on homologous domains and on diverse full-length proteins are different biological regimes. The JUN effect is not established on SH3. Eight partners supply limited uncertainty information, and partner bootstrap intervals are conditional on this development cohort rather than evidence across multiple independent families. Previously used families are not fresh blinded final confirmation data.

Calibrated neighbor transfer, softmax similarity weighting, ridge and collaborative filtering are prior art. Adding sequence-based source similarity is not automatically new architecture. No exact-mechanism novelty has been established.

## Validation and preservation

Fourteen focused tests pass, including literal V36 operator equality, support-only access, raw centering behavior, source-weight normalization, beta=0 ablation and invalid inputs. Full inherited repository suite: 250 passed, 3 existing opt-in skips. No final holdout was opened, previous branches altered, failed protocol retuned, or V19 confirmation rerun.
