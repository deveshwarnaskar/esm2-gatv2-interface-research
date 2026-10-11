# V49 RA-SACT — KRAS retrospective third-family stress test freeze — 2026-10-11

**STATUS: FROZEN BEFORE THIS V49/KRAS SCORE RUN. Novelty claim: NONE. Protected original final holdout remains SEALED.**

## Scientific status

This is a **retrospective independent-family stress test of the already-frozen V49 RA-SACT policy**, not a pristine prospective external validation. KRAS was studied earlier in this repository during V28, so its outcomes were part of the project history before this V49 stress test. No result from this run may be used to alter V49.

The purpose is narrower: apply frozen V49 unchanged to a safe third interaction family and record whether the source-only reliability gate admits sequence transfer or returns the experimental-only fallback.

## Frozen outcome cohort

Reuse the corrected V28 KRAS high-confidence cohort exactly:

- source: Weng et al. Supplementary Table 5;
- required SHA-256: `a517f2493f5edf5a70e2f6cfd948461f17a7bf8f1c0d495768a405bcdd5374df`;
- filter: `ddG_conf == 1`, excluding WT;
- six contexts in fixed order: `RAF1`, `PIK3CG`, `RALGDS`, `SOS1`, `DARPin K27`, `DARPin K55`;
- exactly 352 high-confidence mutation identities common to all six contexts;
- six leave-one-partner-out outer folds;
- exactly 19 target calibration measurements selected by the existing source-only high-variance rule;
- exactly 333 disjoint evaluation measurements;
- calibration/evaluation overlap must be zero.

No mutation identity, value filter, budget, fold, probe rule, or metric may change after this freeze.

## Frozen partner-sequence representation

Use the deposited partner constructs from one prespecified RCSB PDB polymer entity per context. Fetch the polymer-entity canonical sequence from the RCSB Data API at run time; do not hand-edit sequences.

| KRAS context | PDB | partner polymer entity | rationale |
|---|---|---:|---|
| RAF1 | `6VJJ` | `2` | RAF1 Ras-binding-domain construct |
| PIK3CG | `1HE8` | `1` | deposited PI3K-gamma partner construct |
| RALGDS | `1LFD` | `1` | RalGDS Ras-binding-domain construct |
| SOS1 | `1NVW` | `2` | deposited SOS1 partner construct |
| DARPin K27 | `5O2S` | `2` | DARPin K27 |
| DARPin K55 | `5MLA` | `2` | DARPin K55 |

This representation is deliberately mechanical and auditable. Construct-length heterogeneity is part of the stress test and is not repaired post hoc. Sequence distance is the exact V49 normalized unit-cost Levenshtein distance.

## Frozen V49 policy

Reuse V49 constants and semantics unchanged:

1. In each outer fold use only the five source contexts to build `D_seq` and `D_land = 1 - Spearman(source landscape_i, source landscape_j)`.
2. Run the exact one-sided Mantel gate with 5,000 permutations, alpha `0.05`, seed `20261010 + outer_fold_index`.
3. Gate eligibility requires `rho > 0` and `p_one_sided < 0.05`.
4. Select the matched ACST candidate by the existing leave-one-source-context-out inner protocol.
5. If gate-ineligible, RA-SACT must return ACST exactly.
6. If gate-eligible, compare the best ACST inner score with the frozen SACT grid `tau in {0.1,1,10,100}`, `beta in {0,0.5,1,2,4,8,16}`. SACT is selected only if strictly better; ties return ACST.
7. SACT weights remain `softmax(-d_cal/tau - beta*d_seq)`.

No new candidate, threshold, representation, grid point, fallback, or tie rule is permitted.

## Reporting

Report per fold: gate rho/p/eligibility, selected family, ACST and RA-SACT Spearman, and exact fallback equality. Report equal-weight macro Spearman across six held-out partners and 20,000 partner-level bootstrap intervals using seed `20261010`.

There is **no new PASS threshold** invented for this retrospective test. Positive, neutral, or negative outcomes are all preserved. This run cannot by itself upgrade the publication verdict to pristine external validation because the KRAS family existed earlier in project history.
