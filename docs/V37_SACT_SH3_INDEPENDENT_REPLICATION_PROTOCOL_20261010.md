# V37 SACT SH3 independent-family replication — frozen protocol — 2026-10-10

**STATUS AT FREEZE: PROTOCOL ONLY. No V37 outcome has been inspected. Novelty claim: NONE. Protected original project final holdout remains SEALED.**

## Purpose
V36 Sequence-Anchored Calibrated Transfer (SACT) was a strict development-side improvement on the previously used JUN/bZIP family. V37 tests whether the same sequence-plus-calibration weighting idea transfers to the independent SH3/Myo3 interaction family already used for V23/V26.

This is a falsification-oriented replication. V37 is not allowed to retune the outer evaluation after seeing SH3 results.

## Frozen source and geometry
- DMS source: `Landrylab/Dibyachintan_et_al_2024` commit `f6fbf472f0a23708d8771f00e1d1e17a5247107a`.
- Exact V19/V23/V26 Myo3 SH3 target identities: `Aim21, Arc18, Bbc1, Bzz1, Lsb3, Osh2, Pan1, Srv2`.
- Exact four outer folds from the frozen SH3 loader.
- Target sequence table must satisfy the already frozen SHA-256 `424a0d69d9cc11af20ab70bcdb7d7f5bef94a742fead18173eee58f43f980a30`; all eight sequences must be canonical and present. No inferred, fabricated, or substituted partner sequence is permitted.
- Exact DMS geometry from V26: 58 Myo3 sites x 8 partners x 19 non-WT amino acids.
- Per outer fold, six training-only high-variance anchor sites are selected exactly as V26. Only the first anchor site (19 measurements) is available for held-out-partner calibration; all six anchors remain excluded from evaluation, leaving exactly 52 evaluation sites per held-out partner.
- No calibration/evaluation overlap.
- Original protected project final holdout is not opened.

## Frozen SACT operator
For a held-out partner `t` and each source partner `s`, compute:

`d_cal(s,t)` = the exact V26 centered 19-AA calibration MSE on the one allowed calibration site.

`d_seq(s,t)` = normalized Levenshtein distance between the real, hash-pinned partner protein sequences.

For candidate `(tau,beta)`:

`w_s = softmax_s( -d_cal(s,t)/tau - beta*d_seq(s,t) )`

and predict the entire held-out mutation landscape by the weighted source-landscape average.

The only family adaptation from V36 is that `d_cal` is the already-frozen centered SH3 calibration mismatch used by V26, so the sequence term is tested on exactly the same SH3 measurement budget and normalization as the strongest matched simple baseline.

## Frozen candidate grid and selection
Use the exact V36 grid:
- `tau in {0.1, 1.0, 10.0, 100.0}`
- `beta in {0.0, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0}`

Select one `(tau,beta)` per outer fold using leave-one-training-partner-out inner validation only, maximizing macro panel Spearman. Deterministic candidate ordering breaks ties. No SH3 outer score may influence selection.

## Frozen comparators / ablations
1. **SIMPLE_SELECTOR** — exact V26 matched simple family and training-only selection. This is the primary baseline and must reproduce V26 macro panel Spearman `0.7661099865047234` exactly (tolerance `1e-12`).
2. **CONSENSUS** — exact V26 zero-target-measurement source mean; expected macro panel Spearman `0.7576501349527665` (tolerance `1e-12`).
3. **SACT_NO_SEQUENCE** — identical SACT machinery with `beta=0`; `tau` selected using the same inner protocol.
4. **SACT_NO_CALIBRATION** — sequence-only source weighting `softmax(-beta*d_seq)` with `beta in {0.5,1,2,4,8,16}` selected using the same inner protocol. It sees no held-out DMS calibration values.

## Metrics and uncertainty
Primary metric: macro panel Spearman across the exact 8 x 52 held-out evaluation panels.

Secondary: top-1 and top-3 recovery using the same V26 panel metrics.

Uncertainty: exact V22/V23/V26 stratified bootstrap scheme, 20,000 replicates, seed `20261010`, preserving equal partner weighting and resampling within each partner's 52 evaluation sites.

## Preregistered promotion gates
V37 is a **replication PASS** only if all of the following hold:
1. Exact V26 SIMPLE_SELECTOR and CONSENSUS reproduction invariants pass.
2. SACT macro Spearman is positive with bootstrap lower bound > 0.
3. `SACT - SIMPLE_SELECTOR` paired bootstrap 95% CI lower bound > 0.
4. SACT beats SIMPLE_SELECTOR on at least 5 of 8 held-out partner identities by partner-level mean Spearman.
5. A positive sequence coefficient (`beta>0`) is selected in at least 3 of 4 outer folds.
6. `SACT - SACT_NO_SEQUENCE` paired bootstrap 95% CI lower bound > 0.
7. `SACT - SACT_NO_CALIBRATION` paired bootstrap 95% CI lower bound > 0.
8. Exactly one 19-measurement calibration panel is used per held-out partner, all six frozen anchor sites remain excluded from evaluation, and calibration/evaluation overlap is zero.
9. Sequence/source integrity checks pass and the original protected final holdout remains sealed.

Any failed gate means **V37 replication FAIL**. The result is preserved without post-hoc retuning. A failure does not erase the V36 JUN result; it restricts the architecture claim to the family where it was demonstrated.

## Claim policy
Even a V37 PASS does **not** establish worldwide mechanism novelty. It would support cross-family empirical transfer of the frozen SACT mechanism and would trigger a separate exact-mechanism prior-art audit. Until that audit is complete, novelty claim remains `NONE`.
