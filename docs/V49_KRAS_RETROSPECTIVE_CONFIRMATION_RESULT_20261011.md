# V49 RA-SACT — KRAS retrospective third-family stress-test result — 2026-10-11

**STATUS: `V49_KRAS_RETROSPECTIVE_COMPLETE`. Protected original final holdout: SEALED. Post-hoc tuning: NONE.**

This result applies the already-frozen V49 RA-SACT policy to the previously established V28 KRAS six-partner high-confidence cohort. Because KRAS was already present in project history before V49, this is **retrospective third-family evidence**, not pristine untouched prospective validation.

## Provenance

- branch: `research/v49-kras-retrospective-gpt56-20261011`
- pre-score protocol freeze: `docs/V49_KRAS_RETROSPECTIVE_CONFIRMATION_FREEZE_20261011.md`
- exact Weng Supplementary Table 5 SHA-256: `a517f2493f5edf5a70e2f6cfd948461f17a7bf8f1c0d495768a405bcdd5374df`
- 352 high-confidence mutation identities shared by all six contexts
- 19 source-selected calibration measurements per held-out context
- 333 disjoint evaluation measurements
- six leave-one-partner-out folds
- successful GitHub Actions run: `38141108831`
- workflow artifact: `v49-kras-retrospective-confirmation`
- artifact ID: `11702737754`
- artifact ZIP SHA-256: `722a1ad2dc20b22414c05addf3f91dadb8608827927a974fc6578f68d6582d41`
- machine-readable result: `results/v49_kras_retrospective_20261011/result.json`

## Primary result

| Quantity | Result |
|---|---:|
| RA-SACT macro Spearman | `0.7301910344` |
| ACST macro Spearman | `0.7301910344` |
| RA-SACT − ACST | `0.0000000000` |
| always-on SACT macro Spearman | `0.7319669789` |
| always-on SACT − ACST | `+0.0017759445` |
| always-on SACT − ACST bootstrap 95% CI | `[-0.0114790499, +0.0134739205]` |
| source-only gate eligible | `0/6` folds |
| sequence-aware expert selected | `0/6` folds |
| exact ACST fallback on all fallback folds | `true` |

The frozen source-only gate rejected sequence transfer in every KRAS fold. Therefore RA-SACT returned the matched ACST prediction exactly in all six held-out partner contexts.

## Per-context results

| Held-out context | gate rho | one-sided p | eligible | RA-SACT Spearman | ACST Spearman | always-SACT Spearman |
|---|---:|---:|---|---:|---:|---:|
| RAF1 | `-0.41818` | `0.96841` | no | `0.88428` | `0.88428` | `0.88163` |
| PIK3CG | `-0.43161` | `0.78284` | no | `0.79273` | `0.79273` | `0.79819` |
| RALGDS | `-0.34545` | `0.81684` | no | `0.93433` | `0.93433` | `0.90607` |
| SOS1 | `-0.44985` | `0.81164` | no | `0.63046` | `0.63046` | `0.65347` |
| DARPin K27 | `-0.23636` | `0.77684` | no | `0.33695` | `0.33695` | `0.33695` |
| DARPin K55 | `-0.48025` | `0.94881` | no | `0.80241` | `0.80241` | `0.81550` |

All six source-only sequence/landscape associations are negative, with no fold remotely satisfying the frozen positive one-sided eligibility rule.

## Interpretation

This is a useful **protection-regime** result rather than a sequence-gain result.

1. KRAS does not provide training/source evidence that partner sequence distance is a reliable landscape-transfer cue under the frozen representation.
2. V49 consequently refuses the sequence prior in all six folds and reproduces ACST exactly.
3. Always-on SACT is only `+0.00178` macro Spearman above ACST, with a wide paired 95% interval crossing zero (`[-0.01148,+0.01347]`). Therefore this retrospective cohort does not demonstrate a statistically reliable sequence-transfer opportunity that the gate incorrectly suppressed.
4. This extends the observed conservative behavior beyond SH3 to a distinct six-partner KRAS interaction family.
5. It does **not** create a new positive RA-SACT-over-ACST result and does not justify universal-superiority language.

## Integrity

- exact source hash enforced: PASS
- 352 common high-confidence identities: PASS
- 19 calibration / 333 evaluation per held-out context: PASS
- calibration/evaluation overlap: zero
- all six context profiles distinct under exact-equality checks
- protected original holdout opened: `false`
- post-score tuning: `false`
- no V49 threshold/grid/fallback modification

Two earlier CI failures were implementation-only import-chain issues involving unused legacy `torch` dependencies. They occurred before scoring and did not change any scientific choice. The successful scorer isolates the frozen statistical components from those unused model dependencies.

## Publication consequence

KRAS strengthens the manuscript's evidence for **regime dependence and conservative fallback**, because a third, safe interaction family also fails the sequence-reliability gate and RA-SACT does not force sequence transfer.

However, KRAS was already examined earlier in the repository at V28. Therefore it cannot fill the remaining requirement for a genuinely untouched, non-sensitive, prospectively frozen independent family. The publication-readiness decision remains:

**B — INTERESTING BUT NOT YET PUBLICATION-READY.**

The smallest remaining evidence gap is still one pristine non-sensitive family/dataset that satisfies the same access geometry under a protocol frozen before any project-level outcome inspection.
