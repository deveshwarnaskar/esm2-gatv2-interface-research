# Bounded CAPRI T050 source-access probe — 6 October 2026

**Status:** score-blind metadata/source access only; no candidate-family clearance or model scoring. This is a lead for the separate data engine, not a selection of T050 into a training or evaluation cohort.

[Official CAPRI target page](https://scoreset.org/index.php?T050) provides, per interface:

- [T050.1 native target PDB](https://scoreset.org/targets/T050.1.pdb) and [full source JSON](https://scoreset.org/targets/T050.1.json);
- [predictor classification CSV](https://scoreset.org/database/P-T050.1.csv) and [predictor model PDB.gz](https://scoreset.org/database/P-T050.1.pdb.gz), plus separate uploader/scorer links on the same page.

The predictor CSV has a labeled header, 357 data rows, and fields including `identification`, `classification`, `nclash`, `fnat`, `dockq`, ligand/interface RMSD, target/ligand coverage and MD5. Its first row is `T50_P01.M01`, labeled `incorrect` with DockQ 0.0152; **do not select based on this label alone**. A HEAD request reports predictor PDB.gz Content-Length **27,578,352 bytes**, Last-Modified Wed 27 Apr 2022 08:41:51 GMT. The full per-interface JSON is about 2.33 MB and enumerates 1,948 decoys across predictor/uploader/scorer sources. The page's summary chart reports 1,728 incorrect, 153 acceptable, 67 medium, zero high; source definitions and the actual model coordinates still need verification.

The native source PDB and [RCSB 3R2X](https://files.rcsb.org/download/3R2X.pdb) both expose chains A/B/C with matching 322/171/82 residue mappings and N/CA/C/O. Under independent rigid alignment the backbone RMSDs and relative target displacement are effectively zero (floating precision). See [real-PDB geometry smoke test](../results/pose_audit_rcsb_3r2x_smoke_20261006/README.md). This checks source chain mapping but does **not** validate any docking decoy. The source target PDB header refers to a submitted model name; coordinate comparison is more reliable than its title string.

**Next:** have the data engine pin exact bytes/hash of the CAPRI files it downloads, inspect model index versus CSV identity, reject altered binder sequences/backbones and missing atoms, and freeze physical/contact-retention thresholds before baseline scoring. CAPRI T050 may overlap known influenza HA target/domain or historical binder families; run both-chain exclusion against all protected anchors first. Do not treat T050 as an independent unseen family yet.
