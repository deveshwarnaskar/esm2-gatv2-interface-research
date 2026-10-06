# V4 family/domain decision — 2026-10-06

Status: **FAIL — 4 clean transitive family components, below frozen minimum 5. BASELINE GATE NOT AUTHORIZED. NOVELTY CLAIM: NONE.**

V4 carried forward the three locked V3 clean components (`7N3T`, `9HAC`, `9HAD`) and screened exactly five newly frozen official RCSB designed-binder complexes under the unchanged protected-anchor rule.

Source-level additions all passed complete N/CA/C/O and native-contact checks. The family screen then found only `9S83` anchor-clean. `43NO` was excluded by exact/near-exact VEGFA target overlap with historical train `5O4E`; `23WU` by a binder-domain hit to protected historical final/test record `5YR0`; `8ZNL` by binder overlap with post-release `8S1X` and target overlap with Dockground component `3RNK`; `9MF4` by binder-domain overlap with post-release `9CLB`.

The clean union therefore contains exactly four independent components: `7N3T`, `9HAC`, `9HAD`, `9S83`. The pass threshold was frozen at >=5 before family screening, so V4 stops before docking/pose generation and baseline scoring.

Machine-readable family manifest SHA256: `3f35431db0da87a044ad3710c1f0f75b08e0ac4cd09533c12fd0bca72c5b7da2`.

No historical validation/final record was model-scored, no model output was used for source/family selection, and no threshold was relaxed.
