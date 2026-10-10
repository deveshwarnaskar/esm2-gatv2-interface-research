# Rockefeller V49 final-confirmation preregistration — 2026-10-11

**FINAL STATUS: `FROZEN BEFORE C144 OUTCOME ACCESS`.**

This is the executable V48-compatible freeze for the single prospective external confirmation of the already-frozen V49 RA-SACT development policy. It was committed only after the outcome-blind Rockefeller qualification passed and before the 34.3 MB mutation-outcome object was downloaded. No C144 escape value was used to choose any item below.

Implementation parent commit: `ab2e9aa1f0b6994dafebe6ccf9c22fb9572ac8bf`

Pre-release safety workflow: GitHub Actions run `38080675289`, PASS. It executed the scorer tests and verified that the final outcome object was absent.

## 1. Frozen method and evidence lineage

- Final development policy: **V49 Regime-Adaptive Sequence-Calibrated Transfer (RA-SACT)**.
- V49 frozen protocol commit: `341b9186d125e9fcb687cc2635dd97c13ff77fe4`.
- Verified V49 R1 result commit: `72283a8b2c043b66a832a0e34b78028eb7308e02` (`V49_RA_SACT_R1_PASS`).
- Final scorer: `scripts/experiments/run_final_rockefeller_v49.py` at the implementation parent commit above.
- One-shot workflow: `.github/workflows/final_rockefeller_one_shot.yml` at the implementation parent commit above.
- No V50/V51 architecture search is permitted from this result.
- The original protected PINDER test is not used here and remains sealed.

## 2. Frozen external family and target

Outcome-blind qualification record: `docs/ROCKEFELLER_OUTCOME_BLIND_QUALIFICATION_RESULT_20261011.md`.

Source repositories:

- `jbloomlab/SARS-CoV-2-RBD_MAP_Rockefeller` at `5cda2577fe4245040aef629f57a064124da2bc20`;
- `jbloomlab/SARS-CoV-2-RBD_DMS` library at `14a3beb05df714e9881685871852b825d79d1b9c`.

The seven prospectively qualified antibody contexts are `C105`, `LY-CoV016`, `C144`, `C002`, `C121`, `C135`, and `C110` on the same 201-aa RBD mutable reference.

Target selection was frozen outcome-blind as the first antibody under ascending `SHA256(UTF-8 identifier)`. Therefore:

- protected final target: **C144** (`C144_400`);
- source contexts: `C105_400`, `CB6_400` (= LY-CoV016), `C002_400`, `C121_400`, `C135_400`, `C110_400`.

Target identity cannot be changed after scoring.

## 3. Frozen outcome object and endpoint

Only the Git-LFS pointer metadata was read before this freeze.

- file: `results/escape_scores/escape_fracs.csv`;
- object SHA-256: `45c720c9287c05d8855457447093e17b5922502e11d4a99942ccf9386714f409`;
- exact size: `34295963` bytes;
- use only `library == "average"`;
- mutation endpoint: `mut_escape_frac_epistasis_model`;
- condition mapping is the seven mappings frozen above.

The workflow must abort before scoring if the bytes or schema do not match.

## 4. Frozen partner-sequence channel

Use official RCSB polymer FASTA for the source-declared PDB entries and the exact qualification rule: identify the two unique antibody polymer sequences by the frozen alias, sort the two sequences by SHA-256, concatenate them, and preserve deposited symbols literally.

Representation hashes:

- C002 / 7K8S: `3218a9a3f938d5d7d85f26d8d4947f89dece3c608f4bf3194e68200a9cfae045`;
- C105 / 6XCN: `a4ff656580a7ed756fc761e34e688495711d97298b17e279618c675fc533c6f8` (one deposited `X`);
- C110 / 7K8V: `2f1da765c5b28080d282269c5ce678260b2d570014723e56c562a285761660fa`;
- C121 / 7K8X: `810a8c7581ed2d540ea7cf7664229d57fee347c29deded0b6810e4b398e7c3fe`;
- C135 / 7K8Z: `6e06d9a25cd7e7da733dcb2c812cc560cfe17c32b8385718466cbebab44ba0c1`;
- C144 / 7K90: `c528b2213fe044b92b5b11a7c5238725004eebe06a625f6c8231d9be2e779560`;
- LY-CoV016 / 7C01: `a8ceaf05e5efc7618987abb21791d64cd5b8d087a37a2e74c6124ba6504851`.

Sequence distance is normalized unit-cost Levenshtein divided by maximum representation length. `X` is an ordinary literal mismatch symbol; it is never guessed or imputed.

## 5. Mutation cohort and 19-label target access

Canonical mutation identity is `wildtype + label_site + mutation`, with both residues in the standard 20 amino acids and mutant != wild type.

1. Start from mutations with a finite published endpoint in **all six source contexts**.
2. Source-only calibration priority is descending population variance across the six source values, with mutation identity ascending as the deterministic tie-break.
3. After the protected object is released, target availability may only skip rows whose C144 endpoint is missing/non-finite. **C144 value magnitude cannot affect priority.**
4. Expose exactly the first **19** target-available mutations in that frozen source-only order as C144 calibration labels.
5. Evaluation is every other target-available source-complete canonical mutation.
6. The 19 support identities are excluded from evaluation with zero overlap.
7. If fewer than 119 target-available source-complete mutations exist (19 support + 100 evaluation), classify `FINAL_CONFIRMATION_ABORT_INTEGRITY`; do not substitute another target or dataset.

This is a label budget, not a 19-residue panel. No calibration identity may be selected from C144 effect magnitude.

## 6. Frozen training-only regime gate

Using only the six source contexts:

- `D_seq`: pairwise normalized Levenshtein distances among source partner representations;
- `D_land`: `1 - Spearman` between complete source mutation landscapes;
- statistic: Spearman correlation of the upper triangles;
- one-sided Mantel permutation test;
- 5,000 permutations;
- seed `20261011`;
- eligible iff `rho > 0` and `p_one_sided < 0.05`.

No C144 outcome value enters the gate.

## 7. Frozen candidate grids and inner selection

ACST/SIMPLE_SELECTOR candidate order is fixed as:

1. `CONSENSUS`;
2. `NEAREST`;
3. `KNN(k)` for `k = 2, 3, 5, 10`;
4. `SOFTMAX(lambda)` for `lambda = 0.1, 1, 10, 100`;
5. `FULL_RIDGE(lambda)` for `lambda = 0.01, 0.1, 1, 10, 100`.

SACT grid is the Cartesian product:

- `tau = 0.1, 1, 10, 100`;
- `beta = 0, 0.5, 1, 2, 4, 8, 16`.

For each pseudo-target source context, its remaining five source contexts are the inner sources. Its 19-label support is recomputed from **inner-source-only variance** using the same deterministic rule. Candidate score is mean leave-one-source-out Spearman over the disjoint pseudo-target evaluation mutations. Candidate-order ties are deterministic.

The final RA-SACT family decision is frozen:

- if the source-only Mantel gate is ineligible, select ACST exactly;
- if eligible, select SACT only if its best inner mean Spearman is **strictly greater** than the best ACST inner mean Spearman;
- otherwise select ACST (including exact ties).

For actual C144 prediction, both families receive the identical 19 exposed target labels. SACT source weights use `log w_s = -d_cal/tau - beta*d_seq`; ACST uses the frozen SIMPLE_SELECTOR definitions. No final-target evaluation label can enter model selection.

## 8. Baselines and metrics

Primary matched-access comparator: **ACST/SIMPLE_SELECTOR**, with the same six sources and the same 19 C144 calibration labels.

Primary metric: **Spearman rank correlation** across all C144 evaluation mutations; higher is better.

Secondary descriptive metrics, frozen before release:

- centered RMSE;
- top-50 mutation overlap.

No secondary metric can rescue a failed primary rule.

## 9. Uncertainty

Use a paired **RBD-position block bootstrap**, because mutations at the same position are not independent generalization units.

- block = `label_site`;
- sample the observed evaluation positions with replacement, preserving every evaluation mutation within each sampled position;
- 20,000 replicates;
- seed `20261011`;
- 95% percentile confidence intervals;
- compute both RA-SACT absolute Spearman and paired `(RA-SACT - ACST)` Spearman difference.

If >1% of bootstrap replicates are undefined, classify `FINAL_CONFIRMATION_ABORT_INTEGRITY` rather than changing the resampling method.

## 10. Prospectively frozen interpretation

Integrity/schema/hash/cohort failures are `FINAL_CONFIRMATION_ABORT_INTEGRITY`. Scientific underperformance is never an integrity abort.

### If RA-SACT selects the SACT expert

`FINAL_CONFIRMATION_PASS` iff all are true:

- RA-SACT point Spearman > 0;
- 95% block-bootstrap lower bound for RA-SACT Spearman > 0;
- point `(RA-SACT - ACST)` Spearman > 0;
- 95% block-bootstrap lower bound for `(RA-SACT - ACST)` > 0.

`FINAL_CONFIRMATION_FAIL` if RA-SACT point Spearman <= 0 **or** point `(RA-SACT - ACST)` < 0.

Otherwise: `FINAL_CONFIRMATION_INCONCLUSIVE`.

### If RA-SACT selects the ACST fallback

The predictions must be bitwise identical to ACST. Then:

- `FINAL_CONFIRMATION_PASS` iff RA-SACT point Spearman > 0 and its 95% block-bootstrap lower bound > 0;
- `FINAL_CONFIRMATION_FAIL` iff RA-SACT point Spearman <= 0;
- otherwise `FINAL_CONFIRMATION_INCONCLUSIVE`.

A fallback PASS confirms the preregistered regime-adaptive policy's protected predictive behavior on this external target; it does **not** establish an incremental sequence benefit on Rockefeller.

## 11. One-shot rule and claim boundary

The push that creates this freeze is the only event authorized to release/download the C144-containing outcome object and run `.github/workflows/final_rockefeller_one_shot.yml`.

After release:

- preserve raw artifact before interpretation;
- record PASS / INCONCLUSIVE / FAIL / ABORT exactly as above;
- no threshold, metric, support budget, target, cohort, candidate grid, gate, sequence distance, bootstrap unit, or seed can be changed;
- no architecture search resumes from this result;
- an unfavorable result must be reported;
- a rerun is allowed only for a demonstrated pre-scientific infrastructure/integrity defect, with all scientific choices unchanged.

Even a PASS does not establish novel mathematics, universal protein-binder design, affinity prediction, or de-novo binder success. The supported claim remains the narrower low-shot unseen interaction/context landscape-completion policy tested prospectively on one external antibody target after development.