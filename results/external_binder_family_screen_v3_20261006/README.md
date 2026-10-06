# V3 non-immunoglobulin binder family/domain screen

Status: **FAIL: 3 clean transitive family components; preregistered minimum = 5.** No pose generation or sequence-model scoring is authorized from V3.

The source inventory contained nine experimentally resolved designed-binder complexes. The unchanged project family/domain relation was applied to every binder and target chain against 1,028 protected anchor sequences / 596 protected PDB IDs, including historical train/validation/final exclusion anchors, the locked post-release cohort, scored future cohort and all 26 clean Dockground components.

Results:
- source candidates: 9
- anchor-tainted records: 6
- anchor-clean records: 3
- clean transitive components: 3
- clean records/components: `7N3T`, `9HAC`, `9HAD`
- family manifest SHA256: `93530a316be18feb4817f107fc16f996671d83ee7a97506ee4a2dbc63ab5a809`

The three clean records remain separate components under the frozen candidate-family relation. The pass threshold was frozen at >=5 before family screening, so V3 is closed negative. No threshold is relaxed and the clean three are not promoted into a smaller confirmatory set.

Historical validation/final records were used only as exclusion anchors. No model probability, native NLL, pose score, ProteinMPNN output or successor output was read.
