# V65 evidence audit — 2026-10-27

**Status: promising 1-seed validation, not confirmed novelty or real-world binding.**
Built on preexisting V65 branch research/v65-isolated-vhh-kaggle-pilot-20261027 (commit 9e9d68c); does NOT replace earlier negative work, PR 5/6, PR 25, or the sealed original holdout.

## Dataset and isolation
- SAbDab2 ML v0.3.0, Zenodo record 23343734, official 958,679,981-byte archive MD5 75662fe08cb542177971fa3ded2cd800. The official antigen-aware single-domain table abag_split_sd.csv (not antibody-only split) defined original 2,812 train and 678 test records.
- Only SD-H holo structures with protein-only antigens, usable chain/CDRH3 identifiers, canonical heavy sequence included: 1,064 eligible publisher-TRAIN. One PDB overlapping publisher TEST was excluded from TRAIN. Development 1,063 then divided by group-linked connected-component split seed 20261027 into 935 FIT and 128 VALIDATION.
- Graph-family partition uses PDB, SAbDab ID, exact heavy/antigen sequences, antibody–antigen cluster and antigen clusters. Development-only post-hoc audit found **zero** overlap on all these fields and exact CDR-H3.
- Actual parser outputs: 935 valid FIT and 128 valid VALIDATION. Used resolved N/CA/C/O, antigen length cap 192, interface contact threshold CA <10 Å and graph edges CA <12 Å. **Important protocol deviation:** original exploratory draft proposed 8 Å contacts, but V65 executed and reported at 10 Å. Never silently represent this as a frozen 8 Å experiment.
- All publisher TEST (678 entries including 225 preliminary protein-antigen candidates) is encrypted separately on the user's Windows D: drive via AES-256-GCM with Windows-user protected key. Vault authenticated; source raw tar and temporary unsealed copies removed. No TEST datasets, sequence files, vault, keys, raw FIT/VALIDATION CIF archives, personal credentials or original checkpoints are committed.
- Kaggle FIT-only private input deveshwarnaskar/v65-vhh-fit-20261027, separate validation dataset deveshwarnaskar/v65-vhh-validation-20261027. FIT notebook uses pinned file hashes and fails shut on extra mounted files. Pretrained model data overlap beyond exact publisher split is not ruled out.

## Implemented architecture and computation
- Frozen official ByProt ProteinMPNN-CMLM encoder/decoder; solved antigen/binder backbones and antigen identities accessible, binder native identities completely unknown to initialization (masked). Official pretrained ESM2 t6 8M frozen.
- Structural graph: trained GATv2-like learned attention vs matched uniform mean edge aggregation. Graph message/structure residual is injected after real ESM layer 1, with trainable residual head correcting CMLM 20-AA logits.
- Native amino-acid weighted FIT cross-entropy contact weight 3.0; AdamW learning rate 0.0004, weight decay 0.01, seed 7, 4 complete epochs per arm, 935 examples per epoch, 3,740 optimizer steps per arm. Prediction endpoint is **one-pass argmax native sequence recovery**, NOT prior V61/V63 five-pass iterative decoding. Solved complexes (not prospective generated poses) were used.
- Tesla T4 run: frozen pretrained CMLM feature cache ~22.5 seconds, mean training 68.47 seconds, GATv2 72.46 seconds, overall notebook ~205 seconds including startup. The 3,450-second pilot runtime was only a CAP, not a training target.
- Kaggle first launch failed because Kaggle mounted inputs under nested /kaggle/input/datasets; input checker corrected while still rejecting extra files. Second launch failed on newer PyTorch restricted pickle default; allowlisted trusted argparse.Namespace for original ESM2 checkpoint, no global unsafe loader setting. Version 4 completed successfully; original errors preserved as logs.
- Notebook link: https://www.kaggle.com/code/deveshwarnaskar/v65-vhh-structural-recovery-one-hour-blinded-pilot
- FIT losses after epoch 4: mean 0.384600, GATv2 0.380745. **Training loss is not unseen-data accuracy.**

## Frozen-checkpoint, independent development validation (128 structures; 75 family clusters)
Macro per-complex full AA / 10 Å interface AA recovery:
- Official pretrained CMLM only: **53.6747% / 47.7144%**; full NLL 1.44809.
- CMLM+ESM2+mean graph: **79.8306% / 57.2234%**; full NLL 0.76415.
- CMLM+ESM2+GATv2: **79.9847% / 58.5173%**; full NLL 0.75314.

GATv2 vs mean graph: **+1.2939 percentage points** at interface (family-cluster 95% descriptive bootstrap [+0.3526,+2.2848] pp), **+0.1541 points** full sequence (bootstrap [-0.1649,+0.4754] pp). Full-sequence difference interval crosses zero. All validation weights frozen and no gradients; only VALIDATION, trained checkpoints and frozen public pretrained weights accessible. Zero FIT or TEST loaded in validation.

CAVEATS: single seed, previous development used, retrospective backbone and native recovery not affinity/binding/de novo design, pretrained sequence overlap remains unverified, CDR-H3 and family-specific benefit not yet quantified, and the substantial full-sequence increase from CMLM baseline is mostly shared by mean and GATv2 models. Does **not** establish GAT mechanism superiority, de novo effectiveness, publishability, or a previously unknown idea.

## Reproducibility and evidence files
- Code: scripts/v65_preprocess_split_20261027.py, scripts/v65_train_fit_only_20261027.py, scripts/v65_evaluate_frozen_validation_20261027.py, scripts/v65_audit_dev_fit_val_only_20261027.py. The exact train notebook is notebooks/v65_vhh_kaggle_pilot_20261027.ipynb.
- Evidence: results/v65_20261027/partition_plan.json, physical_separation_report.json, fit_quality_report.json, validation_quality_report.json, v65_training_report.json, validation_accuracy_report.json, validation_per_complex.json, logs for two failures and successful run, and SHA-256 artifact manifest.
- Both **2 MB trainable adapter checkpoints** in results/v65_20261027/checkpoints. Public pretrained weights are external; no Git binary dataset archives committed. Executed scripts preserve WSL D-drive paths, so portable reproduction requires adjusting paths.
- Next protocol is docs/V65_MATCHED_SEED_REPLICATION_PROTOCOL_20261027.md; commit protocol before any new training. Final publisher TEST remains sealed unless explicitly authorized after models are frozen.
