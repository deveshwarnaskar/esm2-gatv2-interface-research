# V49 RA-SACT evidence-integration status — 2026-10-11

## Purpose

This document reconciles the current V49 evidence branches after the prospective Rockefeller confirmation, the repaired frozen mechanism ablation, and the publication-preparation documentation were developed on parallel branches. It does not reopen architecture search and does not change any frozen scientific rule.

## Authoritative continuation lineage

Continuation branch:

`research/v49-evidence-integration-sol-20261011`

This branch was created from `c2274f38e9eeda5e91e54ccfd3d6d233f272caa5`, which is a strict descendant of the Rockefeller final-package head `9d435ad0411fc9430699e7ba17bee772fab94332` and therefore preserves the prospective Rockefeller result plus the successful frozen-ablation repair and result.

The existing publication-preparation branch was then merged without scientific-code changes. It contributes only:

- `docs/V49_MANUSCRIPT_DRAFT_20261011.md`;
- `docs/V49_FIGURE_TABLE_PLAN_20261011.md`;
- `docs/V49_SYSTEMATIC_LITERATURE_REVIEW_PASS1_20261011.md`.

## Frozen architecture

The architecture remains:

**V49 — Regime-Adaptive Sequence-Calibrated Transfer (RA-SACT)**

Open-ended V50/V51 search remains stopped. The original protected PINDER final holdout remains sealed.

The validated V49 core is a non-parametric transfer policy. ESM-2, GATv2, RFdiffusion and ProteinMPNN are not components of the frozen final predictor.

## Prospective external confirmation

The Rockefeller seven-context family was qualified before target-outcome access. `C144` was selected prospectively as the protected target, with six source contexts and a 19-label target calibration budget.

Frozen target result:

- source-only Mantel gate: ineligible;
- rho: `-0.007142857142857141`;
- one-sided p: `0.40931813637272546`;
- selected family: ACST, `KNN(k=2)`;
- evaluation mutations: `1,927`;
- evaluation positions: `174`;
- RA-SACT Spearman: `0.41087443383105116`;
- matched ACST Spearman: `0.41087443383105116`;
- RA-SACT minus ACST: `0.0`;
- RA-SACT position-block-bootstrap 95% CI: `[0.33157029755668427, 0.48830304759308873]`;
- post-score tuning: `false`;
- original protected PINDER holdout opened: `false`.

Interpretation: this is prospective evidence for the protective/fallback half of RA-SACT, not evidence of an external performance advantage over ACST.

## Frozen mechanism ablation

The first ablation Actions run failed because an audit helper transcribed the historical V37 calibration weighting as division by the first grid coordinate rather than multiplication. The scientific protocol itself was not changed. Commit `a7025a5b0401677056015c3577dbb3599403ef8e` restored the historical V37 operator in the audit helper.

Successful frozen diagnostic:

- workflow head: `763b054445b0ab2637a3a510a2aeadb9fe2642f3`;
- Actions run: `38112886403`;
- job: `114391931517`;
- conclusion: `success`;
- artifact: `v49-frozen-mechanism-ablation`;
- artifact ID: `11691724459`;
- artifact SHA-256: `6110eebb979dafb583b44858229d29ab12902eedf8aeb48edde4612c54fbfb17`;
- protected holdout opened: `false`;
- post-hoc tuning: `false`.

### JUN/bZIP macro Spearman

| Arm | Spearman |
| --- | ---: |
| RA-SACT | `0.6309003079` |
| Always SACT | `0.6309003079` |
| Regime gate removed | `0.6309003079` |
| Sequence only | `0.6285874740` |
| Experimental only / ACST | `0.6152611202` |
| Calibration only | `0.6128066686` |
| Consensus | `0.6127009802` |

RA-SACT minus ACST is `+0.0156391877`, with paired-bootstrap 95% CI `[+0.0081278630, +0.0239528341]` and wins/losses `34/18` over 52 targets. Sequence-only retains most of this gain (`+0.0133263538`, 95% CI `[+0.0046957825, +0.0222247603]`), whereas calibration-only does not improve over ACST (`-0.0024544515`, 95% CI `[-0.0081881812, +0.0038984429]`).

### MYO3 SH3 macro Spearman

| Arm | Spearman |
| --- | ---: |
| RA-SACT | `0.7661099865` |
| Experimental only / SIMPLE_SELECTOR | `0.7661099865` |
| Regime gate removed | `0.7648954116` |
| Calibration only | `0.7599612011` |
| Always SACT | `0.7587466262` |
| Consensus | `0.7576501350` |
| Sequence only | `0.7562879555` |

Always-on SACT is worse than the experimental-only fallback by `-0.0073633603`, with 95% CI `[-0.0116776316, -0.0031207827]`. Sequence-only is worse by `-0.0098220310`, with 95% CI `[-0.0182651189, -0.0011470985]`. RA-SACT exactly recovers the stronger fallback.

## Mechanistic interpretation supported by the frozen evidence

The supported interpretation is deliberately narrow:

1. Sequence-aware transfer is not universally superior.
2. In JUN, the sequence channel accounts for most of the observed transfer benefit.
3. In SH3, always-on sequence transfer causes measurable negative transfer under the frozen setup.
4. RA-SACT's practical value is therefore the training-only regime-adaptive decision: admit the sequence-aware expert only when source evidence supports it; otherwise use the matched experimental-only fallback exactly.
5. Rockefeller prospectively confirms the fallback behavior on a separately qualified external family.

These results support an architecture-mechanism story, not a claim that any individual ingredient is new mathematics.

## Reconciliation with the parallel publication-readiness branch

`research/v49-publication-readiness-gpt56-20261011` recorded a conservative `B — INTERESTING BUT NOT YET PUBLICATION-READY` verdict on a branch that did not incorporate the Rockefeller final-confirmation lineage. Its specific statement that the evidence package lacked an independent confirmation family therefore describes that branch's evidence subset, not the integrated repository state documented here.

The integrated state now contains the prospectively controlled Rockefeller external confirmation as well as the successful frozen mechanism ablation. This closes the specific evidence gap named in that older readiness document.

It does **not** establish worldwide novelty, acceptance readiness, or universal generalization.

## Current publication status

The project is **ready for manuscript preparation under the existing conservative claim boundary**. This phrase means the architecture, frozen development evidence, prospective Rockefeller confirmation, mechanism ablation, reproducibility records, limitations, manuscript draft and figure/table plan can now be assembled into a coherent paper package without changing V49.

It does not mean:

- operator-level mathematical novelty is established;
- the method is the first few-shot protein-fitness method;
- RA-SACT universally beats ACST or protein language models;
- the protected PINDER holdout should be opened;
- the manuscript is guaranteed to be accepted.

## Remaining work that does not reopen architecture search

1. Complete a second conventional literature-review pass focused on the exact held-out-partner low-shot access regime and source-only reliability/fallback policy.
2. Convert the frozen mechanism-ablation result into paper-facing figure/table material using committed machine-readable outputs only.
3. Produce a clean standalone byte-equivalent reference implementation or packaging layer, with regression checks against frozen predictions.
4. Add per-context heterogeneity/supporting tables where already derivable from committed results.
5. Edit the manuscript for venue style, references, captions and explicit claim controls.

No remaining item authorizes tuning V49 on Rockefeller outer outcomes or opening the original protected PINDER holdout.
