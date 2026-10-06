# V5 both-chain family/domain screen

Status: **PASS FAMILY GATE: 10 clean records in 9 transitive components; minimum = 5. No pose/model score read.**

The four locked V4-clean records were carried forward unchanged: `7N3T`, `9HAC`, `9HAD`, `9S83`. Thirteen new V5 source-eligible records were screened on binder and every target protein entity using the unchanged project relation against 1,028 protected anchor sequences / 596 protected PDB IDs.

New V5 outcome:
- new source candidates: 13
- anchor-clean: 6 (`9DIS`, `8SK7`, `7ZSS`, `7ZRV`, `22XC`, `9DNN`)
- anchor-tainted: 7 (`9BK5`, `9FKD`, `7TYD`, `7ZSD`, `9NNF`, `7XGE`, `7XAD`)
- clean union with V4: 10 records
- clean union transitive family components: **9**
- family manifest SHA256: `1700ebebf3b6fc87459cddd9ae0ecfb2b4066d0fccfdabe1338f52ebceee639e`

`7ZSS` and `7ZRV` are one transitive family component, so they are not counted as two independent families. Historical validation/final records were exclusion anchors only. The frozen >=5-family threshold is met; this authorizes only the next score-blind pose-generation gate.
