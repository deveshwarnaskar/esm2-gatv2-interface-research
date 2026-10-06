# Frozen wrong-pose contact-retention audit — 6 October 2026

**Decision: stop V0 as a test of competing pose-specific amino-acid design.** Preserve the frozen V0 cohort, cache, code and protocol as diagnostic evidence. No successor model was trained, and this is not a test of binding success or a novelty claim.

## Provenance and method

Input is the already-committed `results/successor_pilot_cache_20261005/cache.json`, SHA256 `d08c3581d77b43112a81336027aeb6acc17f868e2342394a88f54a798525ff17`. The deterministic audit is `scripts/audit_successor_frozen_mask_contacts.py`, and its complete per-complex output is [audit.json](audit.json).

For every **frozen native-pose binder design position**, count target C-alpha atoms at distance **<= 8 Å**, separately using native target coordinates and wrong-pose target coordinates in the same frame. This exactly matches the edge condition in `build_interface_graph`. No family allocation, design mask, decoy, model weight or threshold was changed. The cache also contains P0 probabilities; the checked-in audit only verifies their array shape and does not score or fit a successor. P0 native probabilities had been inspected in exploratory analysis, so do not call the six development components an unseen confirmation set.

| Split | Complexes / families | Design residues | Native pose edges | Wrong pose edges | Residues with zero wrong-pose edges | Complexes with zero wrong-pose edges |
|---|---:|---:|---:|---:|---:|---:|
| Train | 20 / 20 | 325 | 953 | 159 | 284 (87.4%) | 12 / 20 |
| Development | 7 / 6 | 122 | 399 | 39 | 109 (89.3%) | 4 / 7 |
| Total | 27 / 26 | 447 | 1352 | 198 | **393 (87.9%)** | **16 / 27** |

Every native design position has at least one native edge by construction. The wrong poses passed the existing **whole-interface** contact-balance rules, but almost all **frozen native design positions** lose target contact. This is a narrower failure of the control for the proposed sequence-design endpoint, not evidence that the physical-feasibility screen was implemented incorrectly.

## Mechanistic consequence

`GeometricInterfaceResidual.forward` gives an exact zero correction when a binder residue has no target graph neighbor. Hence `P_G- = P0` and `U_i(G-) = 0` for 393/447 frozen design positions. The proposed `relu(m - U_i(G+) + U_i(G-))` is then a positive-pose improvement objective at those positions. Even when wrong-pose edges remain, `U_i(G+) - U_i(G-)` cancels P0 algebraically. A positive frozen V0 development result could primarily detect **loss of the native interface**, rather than learning a meaningful alternative residue-level target chemistry. Identity shuffle at G+ and exact no-edge tests remain useful diagnostics, but cannot repair this pose-control confound.

The 20/6 split and the predeclared stop rule are preserved. We will not reinterpret a potential V0 pass as novelty or silently replace unfavorable examples. This structural audit is a reason to avoid spending three-seed training compute on V0 for the proposed claim. Any later revised experiment needs independently sourced binder-relevant complexes and alternative poses with prospectively checked **design-position contact retention**, comparable interface opportunity and plausible all-atom geometry, plus serious complex inverse-folding baselines. Criteria must be frozen before new development scoring. Historical PR #5/#6 negative evidence and the original final holdout remain untouched.

## Validation

The hash-checked Python audit ran on the exact cached JSON and produced the committed output. Command:

`python scripts/audit_successor_frozen_mask_contacts.py results/successor_pilot_cache_20261005/cache.json > results/successor_contact_retention_20261006/audit.json`

It exited successfully with the cached SHA and the 20/7 complex split intact. No training or GitHub Actions job was launched for this audit.
