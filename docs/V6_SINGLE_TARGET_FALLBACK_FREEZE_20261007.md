# V6 measured single-target fallback benchmark freeze — 2026-10-07

**Status: FROZEN BEFORE V6 fallback model scoring. Novelty claim: NONE.** The primary paired target-condition route failed (`V6_PAIRED_GATE_FAIL`: 0 clean paired components versus minimum 5), and the exact-mechanism audit rejects IQDI training under V6. This document freezes the reduced-claim fallback requested by `LONG_RUNNING_ENGINE_ASSIGNMENT_V6_20261007.md`.

## Scientific question

On the pinned AbDesign single-target mutation cohort, does access to the antigen complex improve a standard inverse folder's ranking of **measured single-amino-acid antibody mutation outcomes** compared with the same inverse folder run on the antibody alone, when the exact same wild-type antibody backbone, mutation positions, sequences and scoring convention are used?

This is a descriptive measured benchmark, **not independent confirmation, not affinity prediction, and not a novelty test**. All 14 mapped AbDesign complexes are protected-family tainted under the frozen V6 screen, so no family-generalization claim is allowed.

## Frozen source and endpoint

- Source archive: official AbDesign noncommercial research download, `abdesign.tar.gz`, SHA256 `988ef0c28b92efe5c36fa620cb4aa48164bf3d1c78c5752e4159709dba468e32`.
- Selected table: `datasets_mut.csv`, SHA256 `a7f0c8b8284f5f16d14ab75096c1bd25b2e4eac6a55bcc964bcc5424fbde5f6e`.
- Cohort: rows with `dataset == AbDesign`: **658 single substitutions across 14 PDB complexes and 13 exact antigen sequences**.
- Experimental method: all 658 rows are ELISA.
- Endpoint: `affinity_type == elisa_mut_to_wt_ratio`; larger ratio means stronger assay signal relative to wild type. It is not Kd and will not be called direct affinity.
- Mutation chain: all 658 selected rows mutate the heavy chain (`mutation_chain_id == H`).
- Structure provenance: use the archive's **wild-type refined complex** for each PDB. Do not use the per-mutant modeled/refined structure as model input; that could expose mutation-dependent structural relaxation and would violate the fixed-backbone comparison.

## Exact examples, masks and information sets

For each row, map `mutation_chain_id`, `mutation_pos`, `orig_residue`, and `new_residue` to the corresponding residue of the archived wild-type refined complex using the table's chain IDs/mappings. A row is scoreable only if the wild-type structure contains N/CA/C/O for the mapped residue, the structure residue identity matches `orig_residue`, and the mutant is one of the 20 standard amino acids. Mapping failures are preserved and excluded by this predeclared technical rule only.

Two official ProteinMPNN information sets are compared on every scoreable row:

1. **Binder-only:** wild-type antibody heavy + light chains; antigen chain(s) removed. Only the assayed heavy-chain position is treated as the scored/design position; all other antibody positions remain context/fixed.
2. **Full-complex:** the same heavy + light chains and same heavy-chain mutation position, plus the archived wild-type antigen chain(s) as fixed context.

The target sequence, target structure and all nonmutated antibody residues remain fixed. No per-case outcome may determine inclusion, design mask, chain mapping or scoring mode. The original project validation/final holdout is not used for selection.

## Frozen score

For baseline `m` and mutation WT→a at position i, define

`S_m = log P_m(a_i | fixed WT backbone/context) - log P_m(WT_i | fixed WT backbone/context)`.

The primary experimental variable is `Y = log(elisa_mut_to_wt_ratio)`. This preserves assay direction and makes multiplicative ratios additive without converting them to Kd or ΔΔG.

The antigen-context increment `S_complex - S_binder_only` is reported only as a diagnostic. It is **not** called a learned interaction effect or quality-corrected affinity.

## Frozen metrics

Primary metric: per-PDB Spearman correlation between `S_m` and `Y`, reported separately for binder-only and full-complex ProteinMPNN. Report all 14 PDBs, including negative and undefined correlations.

Secondary metrics: per-PDB Pearson correlation with `Y`; beneficial/deleterious sign accuracy using ratio >1 versus <1 (exact 1 is neutral and excluded from sign accuracy); and top-decile beneficial enrichment within each PDB when enough scoreable mutations exist. Aggregate summaries use equal-PDB weighting and bootstrap the **13 exact antigen-sequence clusters** with 10,000 deterministic resamples, seed 49317. Mutation rows are never treated as independent families.

Primary paired comparison: for each PDB compute `Spearman_complex - Spearman_binder_only`; summarize its median and antigen-cluster bootstrap interval. No significance language is used if the small/overlapping panel does not support it.

## Baselines and execution order

1. Official full-backbone ProteinMPNN `v_48_020`, binder-only and full-complex, identical scoreable rows/masks.
2. Sequence-only control: AbDist if its pinned code/data interface can be reproduced without outcome-dependent case choice; otherwise record an explicit feasibility failure.
3. Antibody inverse-folding controls (ESM-IF/AntiFold/AbMPNN) only if they can score the identical frozen mutation rows with reproducible weights and chain context. Missing compatibility is reported, not silently substituted.
4. LigandMPNN protein-complex mode may be added only with the same rows/masks and clearly documented input visibility.

No new IQDI/APUIF/CIGAT/successor model will be trained from this fallback. ESM-2 8M remains a sequence-only mechanism control only if used.

## Interpretation guardrails

- These 14 AbDesign complexes are all protected-family tainted in the V6 family screen; results are **descriptive overlap-contaminated baseline evidence**, not independent confirmation.
- Native NLL/recovery, ProteinMPNN mutation log-odds, model confidence, ELISA ratio and any structural score are distinct outcomes.
- Antigen-context improvement, if observed, is not new by itself: Hsu and Janusz already study this question and must be cited as prior empirical precedent.
- Baseline ties or binder-only wins are preserved as valid negative results.
- No case is removed because a baseline performs poorly; only frozen mapping/completeness failures are allowed.
- No original final holdout is opened for selection.

### Decision log

**FACTS:** 658 selected AbDesign single substitutions; 14 PDB complexes; 13 exact antigen sequences; all heavy-chain substitutions; all ELISA mut/wt ratios; all 14 source records are protected-family tainted under V6.

**FAILURES:** the true paired target-condition family gate failed; this fallback cannot test the proposed paired interaction-specific architecture or independent family generalization.

**HYPOTHESIS:** full-complex inverse-folding context may rank measured single-target mutation outcomes differently from antibody-only context on this fixed frozen benchmark.

**NOVELTY CLAIMS:** NONE.
