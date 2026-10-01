# Next untouched family cohort: pre-score curation

The first post-release 64-family check exposed shorter-domain historical
overlap and has now been scored. A second cohort is being selected **without
using any model score** for later, separately frozen work. It extends the
same two-protein-entity X-ray query through 1 October 2026, retaining the
3 Å resolution, length, biological assembly and native 8 Å interface gates.
The historical exclusion catalog is expanded from the original 444 PDB
complexes to include **all 64 already scored complexes** and their observed
chains and UniProt accessions. Thus a future representative cannot reuse a
first-cohort PDB, partner sequence family or mapped accession.

The family screen links any two chains by the earlier 30% local BLOSUM62
identity with >=80% bilateral coverage, **or** by >=40% identity over >=40
aligned residues with >=80% shorter-chain and >=40% longer-chain coverage.
It takes transitive components across both partners before selecting one
representative by the existing deterministic rank. All entry metadata,
UniProt responses, source scripts, structure rejections and accepted
coordinate records are retained. The target is **24 new coordinate-qualified
families**; failure to reach it is reported as a failed feasibility gate, not
filled by previously scored families. The earlier 64 and original final
holdout are excluded and cannot be tuned through this curation.

The new families will remain unscored until a successor model, controls and
endpoint are fixed. This sequence criterion still does not rule out remote
fold similarity or protein-LM pretraining overlap; a fold-aware audit is
needed before a strong evolutionary-independence claim.
