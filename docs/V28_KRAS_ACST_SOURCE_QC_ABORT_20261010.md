# V28 KRAS ACST source-QC abort — 2026-10-10

**Status: SOURCE-QC ABORT BEFORE OUTER SCORING. Novelty claim: NONE. Protected final holdout untouched.**

The first execution of the frozen V28 protocol stopped while constructing the six-assay single-mutant matrix, before any ACST or consensus outer score was computed.

The stop condition was a duplicate amino-acid single-mutant identity within an assay. The first observed example was KRAS E62N in `BindingPCA RAF1RBD`. This is consistent with the source study's multi-block library design; overlapping positions can appear in more than one mutagenesis block.

No arbitrary row was selected and no duplicate effect values were inspected to choose a correction.

A source-code audit then identified the authors' public overlap-normalization routine at pinned repository revision `lehner-lab/krasddpcams@825594bff4d2e3a47394bab76571a06ef31f3452`, file `R/krasddpcams__nor_overlap_single_mt_fitness.R`. That routine explicitly handles overlapping single-mutant measurements by inverse-variance weighting `nor_fitness` using `nor_fitness_sigma`, calculates the corresponding combined uncertainty, and retains one amino-acid sequence.

V28 therefore remains unscored at this checkpoint. A separate correction freeze must prospectively adopt the source-authored overlap rule before any rerun. The original V28 freeze commit `ccb99f8` remains preserved as the pre-QC protocol.
