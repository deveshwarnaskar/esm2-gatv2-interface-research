# External binder family/domain screen — 2026-10-06

Status: **score-blind family screen complete; pose/baseline gate not yet passed.** No sequence-model output was read and no novelty claim is made.

## Frozen rule

Both target and binder chains are screened with the same domain-aware relation already frozen for the post-release work: local BLOSUM62, gap open -10, extension -0.5; either >=30% identity with >=80% coverage of both chains, or >=40% identity across >=40 aligned residues with >=80% shorter-chain and >=40% longer-chain coverage. Candidate complexes are linked transitively through any target or binder chain family. A whole candidate component is removed when any member touches an exclusion anchor.

Exclusion anchors are the 444 historical records (including original validation/final records as exclusion-only metadata), the 64 post-release cohort, the 18 future cohort, and all 26 clean Dockground successor components (27 records). No historical validation/final model score is read.

## Outcome

The screen evaluates 29 source-frozen candidates: 10 CAPRI records plus 19 bounded-window SAbDab2 single-domain antibody/protein records, representing 45 unique candidate chain sequences. Against 1,028 unique anchor sequences, 46,260 candidate-anchor pairs were checked and 34,196 passed the length-ratio prefilter into local alignment. Candidate-candidate clustering used 990 pair comparisons.

The 29 records collapse into 5 transitive candidate components. Two components containing 26 records are anchor-tainted; three one-record CAPRI components are family-clean.

Family-clean records:

- `CAPRI:T050 / 3R2X` — binder-specific source description; the only family-clean binder-specific lead.
- `CAPRI:T088 / 6R60` — synthetic/self-assembly source; not binder-specific.
- `CAPRI:T124 / 6EY6` — family-clean by sequence screen, but source ligand mapping is unresolved because the alleged ligand chain is PorM-like and source range metadata duplicates the receptor range. It remains blocked.

All 19 bounded SAbDab2 candidates are individually anchor-overlapping through the binder chain under the frozen rule and belong to one antibody-family component that also contains CAPRI T123/T165. The dominant hits are against the already exposed post-release antibody-like sequence `8RZ0`; one SAbDab2 sequence also has a historical-train hit (`8BPE`). Therefore this bounded SAbDab2 window provides **zero family-clean binder-specific records** under the predeclared rule and is not backfilled or relaxed after the result.

The alpha-repeat/design family component containing CAPRI T042/T053/T054/T096/T097 is tainted by strong binder-chain hits to post-release `9T1M` (and T053 also has a historical-validation chain-domain hit). Whole-component exclusion removes T096/T097 even though they are source-described eGFP binders.

## Boundary and next gate

Family clearance does not imply a usable alternate pose. T050 now proceeds alone to a source-decoy pose gate. The CAPRI predictor archive may be used only score-blindly. Source models that change sequence/backbone are not direct pose-only controls; a source-derived rigid transform may be transferred to the identical native target/binder coordinates only under a separately frozen mapping/geometry rule, with complete provenance. No baseline NLL or sequence-model score may be used for pose selection.

Machine-readable results: `manifest.json`.
