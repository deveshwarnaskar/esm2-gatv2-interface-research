# V28 KRAS ACST overlap-normalization correction — frozen protocol — 2026-10-10

**Status: FROZEN AFTER SCORE-BLIND SOURCE-QC ABORT AND BEFORE V28 OUTER SCORING. Novelty claim: NONE. Protected final holdout remains sealed.**

The duplicate-block abort is resolved by mirroring the source authors' public function `krasddpcams__nor_overlap_single_mt_fitness` from `lehner-lab/krasddpcams@825594bff4d2e3a47394bab76571a06ef31f3452`.

For each of the six frozen BindingPCA assays and each amino-acid sequence with Hamming distance 1 from that assay's WT:

1. read source columns `nor_fitness` and `nor_fitness_sigma` from Supplementary Table 4;
2. for all finite overlapping-block rows with positive finite sigma, compute
   `sum(nor_fitness / sigma^2) / sum(1 / sigma^2)`;
3. treat that weighted value as the single processed landscape value for the amino-acid sequence;
4. retain one deterministic mutation identity `(position, WT, mutant)` per sequence;
5. intersect mutation identities across all six canonical partners exactly as in the original V28 freeze.

This is a source-processing correction, not an architecture or performance change. The primary value semantic is now explicitly the authors' normalized overlap-combined BindingPCA fitness, not raw per-block `fitness`.

All other V28 rules are unchanged: six leave-one-partner-out folds; exactly 19 held-out calibration mutations chosen by training-only variance; exact V27 ACST expert family; inner leave-one-training-partner-out selection; 2,547 expected evaluation mutations if the frozen 2,566 common-mutation invariant survives; Spearman primary; zero-target-data consensus baseline; 20,000 partner bootstrap seed 20261010; strict PASS requires paired lower CI > 0 and wins on at least 4/6 partners.

If the corrected source processing changes the predeclared 2,566 common-mutation or 171-position identity counts, stop again and document the discrepancy before scoring. No threshold, budget, expert family, or outcome criterion may be changed after the corrected run is observed.
