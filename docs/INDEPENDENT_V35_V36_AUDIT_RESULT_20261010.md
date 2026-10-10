# Independent V35/V36 audit and concurrent V37 check — 2026-10-10

**V36: exact raw-data reproduction and retrospective matched-control PASS. Sequence contributes on JUN beyond the matched raw-calibration baseline. V37: related SH3 variant FAIL retained under the stated partner bootstrap. ACST: no new mechanism-level novelty established.**

Own branch: `research/independent-v35-v36-audit-20261010`. The retrospective matched-control operator was committed and pushed in freeze `d4cb380037a2ea44f9e4b453c5efa30e4622b3a2` before computing any additional matched-control outer scores. Existing V36 scores were already known. All inherited results and concurrent branches are preserved; original protected final holdout remains sealed.

## What was independently verified

- Literal V36 implementation is unchanged from its frozen checkpoint `a4ce342714d04cf193cd98e14c49523613283543` to published result `28b1d113ed1989dbabc53855cc1093c802fd6e46`.
- All 15 published V36 macro values, five primary bootstrap summaries and four partner win counts recompute from the published per-partner rows with maximum error 0. All four baseline arms match V31 at every partner and every metric with error 0. This is an arithmetic audit, not a raw-assay reproduction.
- V36 selected beta=4 in all six folds. The reported full inner family beats its best raw-MSE beta=0 candidate in all six training folds (increments 0.01253–0.01775), which supports investigating the sequence term but does not provide the missing matched outer ablation.
- Actual pinned predictor functions disprove the frozen assertion that V36 beta=0 exactly equals V25. V25 centers each calibration profile and multiplies squared distance by kappa; V36 uses raw distance and divides by tau. The effective multiplier grids also differ. The exact equations and counterexample are in the freeze document. This does not negate the literal V36 upgrade.

## V36 metrics

All following absolute CIs were independently computed descriptively from published partner metrics: 20,000 partner resamples, seed 20261010; unadjusted percentile 95% intervals. They do not establish new preregistered outcomes.

| Arm | Spearman [95% CI] | Centered RMSE [95% CI] | Top-10 overlap [95% CI] |
|---|---:|---:|---:|
| SACT | 0.630900 [0.566876, 0.695214] | 0.151706 [0.133400, 0.172058] | 0.294231 [0.230769, 0.357692] |
| ACST | 0.615261 [0.552402, 0.678075] | 0.179934 [0.163621, 0.197770] | 0.213462 [0.155769, 0.273077] |
| CCRC | 0.616206 [0.553685, 0.678711] | 0.148602 [0.130864, 0.168196] | 0.215385 [0.157692, 0.273077] |
| LLRC | 0.615936 [0.554128, 0.677798] | 0.150266 [0.132737, 0.169447] | 0.217308 [0.159615, 0.276923] |
| CONSENSUS | 0.612701 [0.551257, 0.674284] | 0.186931 [0.165269, 0.210251] | 0.209615 [0.153846, 0.267308] |

| Paired Spearman increment | Mean | 95% CI | Partner wins |
|---|---:|---:|---:|
| SACT − ACST | 0.015639 | [0.008128, 0.023953] | 34/52 |
| SACT − CCRC | 0.014694 | [0.008980, 0.020868] | 38/52 |
| SACT − LLRC | 0.014964 | [0.008923, 0.021456] | 38/52 |
| SACT − CONSENSUS | 0.018199 | [0.010928, 0.025942] | 39/52 |

Formal original numerical gate: **PASS**, as reported. Initial arithmetic verification alone could not certify raw-source/access checks, and some original source checks are hardcoded True. Subsequently, the exact source workbook was recovered and the frozen matched-control run below measured the actual 52/294 geometry and 12/282 disjointness. The original arithmetic snapshot is preserved as a record of the earlier scope.

## Frozen retrospective matched-control result

The exact JUN workbook was recovered from the public EuropePMC supplement archive: member `41467_2024_53195_MOESM6_ESM.xlsx`, 33,983,728 bytes, SHA-256 `05a1bb524290bd5f9c85c3cb6db6654f831b7207e397feca7fdd2cbf59b7f236`. The partner table also matches its frozen hash. Direct publisher attempts returned HTTP 502; the successful archive retrieval took approximately 400.57 seconds. Complete source recovery provenance is saved in `source_recovery.json`.

**`RETROSPECTIVE_MATCHED_SEQUENCE_INCREMENT_PASS`**, under the operator and thresholds pushed at `d4cb380037a2ea44f9e4b453c5efa30e4622b3a2` before these additional control scores. Existing V36 outer scores were already known; this is not fresh prospective confirmation.

| Arm | Macro Spearman | Centered RMSE | Top-10 overlap |
|---|---:|---:|---:|
| Exact original V36 | 0.630900307855 | 0.151706458149 | 0.294230769231 |
| Matched raw-MSE beta=0 selector | 0.612806668624 | 0.156013864260 | 0.213461538462 |

V36 minus matched control: **+0.018093639231**, paired partner 95% CI **[0.012326559481, 0.024027549606]**, **40/52** wins. All frozen diagnostic checks pass. Maximum error across all original V36 per-partner metrics is `2.78e-17`; all six full-model selected pairs reproduce exactly. Actual fold access lists are preserved: 12 calibration and 282 evaluation mutation indices, disjoint, and no source partner is in its held fold. The matched control selects tau=1 in folds 0,2,3 and tau=10 in folds 1,4,5.

This resolves the centering/grid attribution confound for this JUN diagnostic: under identical raw calibration geometry, adding the partner sequence prior improves held-out-partner ranking. The original frozen statement of beta=0 equivalence remains incorrect and is preserved in the audit. The controlled result does not establish global mechanism novelty, fresh-family superiority, or de-novo binder experimental success.

## V37 discrepancy and preserved failure

Pinned V37 result: `1cc3a94ecb3f055694d632d6bfa7339936d6eb61`; freeze: `096b428756dbb3baf7fe40f391ecf607467569be`. V37 uses centered calibration and the V26 multiplier grid, whereas V36 uses raw calibration and a reciprocal grid. It is a related cross-family stress test, not an exact V36 operator replication.

V37 calls V22 `bootstrap_nan`, which resamples 52 sites within each of eight fixed partners; its freeze says to resample held-out partners. A unit test with distinct constant partner rows gives a degenerate site-bootstrap CI, while a partner bootstrap remains variable. Reported site-bootstrap intervals are preserved in the copied input. Recomputed partner-bootstrap intervals follow.

| V37 comparison | Mean Spearman | Reported site CI | Correct partner CI |
|---|---:|---|---|
| SACT_SH3 | 0.758747 | [0.741565, 0.775637] | [0.697065, 0.812559] |
| SACT_SH3_minus_CONSENSUS | 0.001096 | [-0.007891, 0.010008] | [-0.008490, 0.010560] |
| SACT_SH3_minus_LLRC | -0.007241 | [-0.014777, -0.000055] | [-0.016523, 0.001071] |
| SACT_SH3_minus_SIMPLE_SELECTOR | -0.007363 | [-0.011678, -0.003121] | [-0.016490, -0.000489] |

V37 wins only 3/8 against SIMPLE_SELECTOR, and beta>0 is selected in 2/4 folds; required thresholds are 5/8 and 3/4. **FAIL remains FAIL**. Correct partner CIs retain a negative interval against SIMPLE_SELECTOR, but the interval against LLRC now includes zero. Raw predictions were not independently reproduced.

## V35 frozen execution — failure preserved

Executed the original `008ad5f494b30ed7cb6237c9e4e5b1dc6595af58` source on this separate branch, with the recovered exact JUN data and pinned V31 baseline choices. No source or hyperparameter was changed. Result: **`V35_SSR_STRICT_UPGRADE_FAIL`**.

| Arm | Spearman | Centered RMSE | Top-10 overlap |
|---|---:|---:|---:|
| SSR | 0.611603236953 | 0.132776992120 | 0.217307692308 |
| BPSAR | 0.594073413520 | 0.129866405560 | 0.217307692308 |
| CCRC | 0.616206353099 | 0.148601786555 | 0.215384615385 |
| ACST | 0.615261120167 | 0.179934076119 | 0.213461538462 |
| LLRC | 0.615936459297 | 0.150266135151 | 0.217307692308 |
| CONSENSUS | 0.612700980150 | 0.186931326879 | 0.209615384615 |

SSR absolute 95% CI [0.547024103807, 0.676108088795]. SSR−CCRC mean -0.004603116147, CI [-0.008684387729, -0.000230448941]; wins 19/52, below the 31/52 threshold.

The exact BPSAR reproduction requirement also fails: expected 0.5940646769158426, observed 0.5940734135201501, difference 0.000008736604. The four non-neural baseline macro values reproduce within 1e-12. Runtime: torch 2.5.1+cpu, numpy 2.3.5, scipy 1.17.0, Python 3.12.14; CPU environment threads 1/4/4 for OpenBLAS/OMP/MKL. The cause of the neural reference discrepancy is unresolved. No tolerance was relaxed, no seed was changed, and no repeated run was used to erase it.

Because exact reproduction is part of the frozen gate, this run cannot be treated as an accepted exact-reference V35 confirmation. It is an explicit execution/reproduction FAIL with preserved runtime-specific diagnostic scores. Full per-partner metrics, bootstrap summaries, correction fractions, losses, checks and descriptive CIs are committed.
## Source and next gate

JUN source: Bendel et al., DOI [10.1038/s41467-024-53195-4](https://doi.org/10.1038/s41467-024-53195-4), GEO [GSE245326](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE245326). Physical partner table: [gdiss/JUN_specificity at 7f8eb6e](https://github.com/gdiss/JUN_specificity/blob/7f8eb6e6a55da5c96be49082e0ac23179db809e3/000-data/TableS1_wt_partners_barcodes.txt). Both mandatory SHA-256 values and loader handling are in the freeze.

The recommended matched JUN ablation is now complete and positive. The next generalization gate should replicate the **exact raw-MSE V36 operator** on an independently frozen benign interaction-partner family, including its matched beta=0 control and actual partner resampling. V37 already supplies a negative result for the centered-distance/full-length-sequence variant; preserve it rather than tuning it. Do not present the JUN diagnostic as fresh confirmation or mathematical novelty.

The inherited independent Hsp90 challenge remains FAIL: ACST 0.267724 versus consensus 0.274578; increment −0.006854, CI [−0.016793, 0.002441]. Full-span SVD fold-in and sibling ridge are algebraically the same operator, numerical error 5.33e-15. These negative results remain untouched.

## Validation

Focused independent audit: 9 passed. Full inherited V27/Hsp90/audit repository suite: 236 passed, 3 existing external-data/checkpoint opt-in skips. No protected input was downloaded, opened, scored or used for parameter selection. This is not a claim that every test newly added on all concurrently diverging remote branches was run.
