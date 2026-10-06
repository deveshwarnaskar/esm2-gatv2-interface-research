# V3 non-immunoglobulin family/domain screen

Status: **FAIL — 3 clean transitive family components, below frozen minimum 5.** No pose generation or model scoring is authorized from V3.

Input source inventory SHA256: `550102f300a941eaf0778cae289c9887dc13cbb16675d3ef463d0cea1513237c`.

The unchanged project domain-aware relation screened every binder and every target chain against 1,028 protected anchor sequences and 596 anchor PDB IDs. Historical validation/final records were exclusion anchors only.

Counts:
- source candidates: 9
- anchor-tainted records: 6
- anchor-clean records: 3
- clean transitive family components: 3
- candidate-anchor pair checks: 17,476
- alignments run: 12,903
- clean-candidate pairwise checks: 15

Clean records/components are exactly `7N3T`, `9HAC`, and `9HAD`, each in its own component. Tainted examples are preserved: `7N1J` direct PDB overlap; `7OPB` binder-domain hit to historical train `7RYG`; `7RDH` binder hit to post-release `9CLB`; `9HAE` binder hit to post-release `9MOJ`; `9H71` binder hit to historical final/test anchor `3W8I`; `9BK6` target hit to post-release `9BK5`.

The frozen pass threshold was >=5 clean components. V3 therefore stops before docking or baseline scoring. This is a negative data result, not evidence against the scientific hypothesis and not a novelty claim.
