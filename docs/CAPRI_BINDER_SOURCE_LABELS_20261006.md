# Four binder-like CAPRI target source-label census — 6 October 2026

**Score-blind source metadata, not a selected cohort.** Queried the official per-target CAPRI v2022 pages [T050](https://scoreset.org/index.php?T050), [T123](https://scoreset.org/index.php?T123), [T124](https://scoreset.org/index.php?T124), [T165](https://scoreset.org/index.php?T165). Each page links predictor, uploader and scorer model files and corresponding classification CSVs. The source category `antigen/antibody` includes T050, a designed non-antibody HA binder by its description; T123/T124 are nanobody target records and T165 is a multichain antibody record.

| Target | Source description | Incorrect docking models | Acceptable | Medium | High | Total |
|---|---|---:|---:|---:|---:|---:|
| T050 / 3R2X | Designed HB36.3 / influenza HA | 1,728 | 153 | 67 | 0 | 1,948 |
| T123 / 6EY0 | PorM-Nt / nanobody | 2,592 | 1 | 0 | 0 | 2,593 |
| T124 / 6EY6 | PorM-Ct / nanobody | 2,142 | 0 | 0 | 0 | 2,142 |
| T165 / 6VN1 | VZV gB / antibody | 1,392 | 4 | 0 | 0 | 1,396 |
| **Total** | Four source records, fewer independent target families | **7,854** | **158** | **67** | **0** | **8,079** |

For T050 the source CSV categories independently sum to the page's chart: predictor 357 rows (305 incorrect, 35 acceptable, 17 medium), uploader 1,451 (1,318/97/36), scorer 140 (105/21/14). These labels classify *docking quality*, not experimental nonbinding or per-design-position contact balance. No source-supplied decoy has passed sequence/backbone identity, atom completeness, clash or contact-retention checks. Neither T050's 220 better-quality models nor T124's all-incorrect pool can be selected for a model result at this stage.

**Access/negative evidence:** the per-target predictor compressed coordinate file for T050 advertises 27,578,352 bytes by HEAD. A remote Node fetch/decompression attempt produced no output within the bounded wait and was terminated; therefore no downloaded coordinate hash or alternate-pose score is claimed. The small official CSVs and native PDB were accessible. The separate engine should acquire/verify coordinates by a reliable bounded transfer, freezing byte hashes and model-index mapping before pose selection, and preserve any download failure. Original validation and final holdout remain untouched for selection.
