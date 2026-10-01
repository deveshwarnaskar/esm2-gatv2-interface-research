# Official PST structure-aware ESM-2 8M external baseline

[Actions run 36846963531](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/36846963531) succeeded with upstream PST source commit `57d9dcd8200900504a19de459450e137867262d7` and official `pst_t6_so` checkpoint SHA-256 `f1f877df55f5cd76663f254cd4b9b4b397261928b74f1569bf962e7e22e5ae88`.
It used the same 64 family IDs, 201 native masked binder residues, canonical-20 NLL and intrachain 8 Å Cα graph. The original validation and final holdout were not touched. Full per-family and per-residue raw scores are in `pst_external_results.json` (SHA-256 `ca595fba2d1d986329a680b2ea74d77387298e1e58dfd307ecb1d607277ed3f5`).

| Family set | Frozen ESM-2 NLL | Official PST NLL | PST minus ESM-2 | 95% family-bootstrap interval |
|---|---:|---:|---:|---:|
| Registered 64 | 2.701985 | 2.700833 | −0.001152 | [−0.109943, +0.106868] |
| Score-blind domain sensitivity 59 | 2.669586 | 2.682186 | +0.012600 | [−0.095234, +0.123678] |

PST was trained by its authors on roughly 542,000 predicted SwissProt
structures; our adapters used 228 train-derived complexes. It has different
parameters, structural integration and possible pretraining homologs, so
this is not an equal-budget comparison. It provides no independent evidence
of a robust intrachain masked-reconstruction gain on this small, diverse
cohort. Individual family effects range from −0.84 to +1.45 NLL and the
interval is wide. This neither proves that structure is uninformative nor
that model scale is the bottleneck. PST has no target pose; it cannot resolve
physical pose utility. The same endpoint and data caveats in the main
confirmation report apply.
