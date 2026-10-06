# AB-Bind paired mutation coordinate audit

Frozen [panel and method](../../docs/AB_BIND_PAIRED_TARGET_MUTATION_GATE_20261007.md), successful [Actions run 37528841855](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/37528841855), artifact ID 11443766275, ZIP SHA-256 `e763d6e5c9346ece2724ddf72f4e23ed9835697d4d5633282613523d812c4631`; complete [machine result](aggregate.json). Source CSV SHA-256 `078ab9b5c64459d5aa2e39cfdfbabdedcd946fa6bccfb49d81f59df2e175e29f`, pinned official Git revision `f5af13df80000ad9e438a6ccf1147bd5f9d55dba`. Six individual PDB file SHA-256s are in the machine result. The first run [37528539260](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/37528539260) failed on source CSV encoding; the next [37528678807](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/37528678807) exposed a last-line count omission. Both failed before producing geometry. The complete source count is 51.

| Same antibody / targets | Paired keys | WT residue mapped in both | Complete site backbone in both | Shared H/L N/CA/C/O | Local binder RMSD |
| --- | ---: | ---: | ---: | ---: | ---: |
| bH1 / VEGF, HER2 (3BDY, 3BE1) | 34 | 34 | 34 | 1716 atoms | 1.139 Å |
| CR1 / BoNT/A1, A2 (2NYY, HM_2NYY) | 9 | 9 | 9 | 1732 atoms | effectively 0 Å |
| E2 / MT-SP1, Epithin (3BN9, HM_3BN9) | 8 | 8 | 8 | 1967 atoms | effectively 0 Å |

The two `HM_` structures have identical aligned binder coordinates to numerical precision; this is **not independent experimental support for their alternate target pose**. The source labels them as separate target contexts and calls the files homology models by convention, but experimental target construct and model provenance require source verification. The bH1 pair has two solved complex structures and is already directly related to ADAPT's 2017 target-specific mutation design and wet-lab work.

This coordinate result confirms only that all 51 mutation strings map cleanly to the source binder structure and the paired binder backbones are compatible. Binding ΔΔG numbers, assay censoring and protein quality were not analyzed; there is **no model performance or novelty result**. Next: verify assay comparability, sign/measurement provenance and protected overlaps, then run frozen official binder-only/full-complex baseline scoring if still eligible. Cluster-level confidence cannot be strong with three systems.
