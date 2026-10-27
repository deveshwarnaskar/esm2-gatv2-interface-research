# V65 FIT-only SAbDab2 Kaggle pilot — 2026-10-27

## Data provenance and isolation
- SAbDab2 ML v0.3.0 (Zenodo 23343734), official `abag_split_sd.csv`, original tar archive 958,679,981 bytes and MD5 `75662fe08cb542177971fa3ded2cd800`.
- Publisher split: 2,812 training records and 678 final-test records.
- Filter to SD-H, holo, protein-only antigen, usable heavy/antigen chains and CDR-H3 metadata. One exact cross-publisher-split PDB identity detected and excluded from training.
- Structural quality filtering yielded 935 FIT and 128 VALIDATION complexes, in physically separate local directories.
- FIT/VALIDATION isolation links `ab_ag_cluster`, antigen clusters, exact antigen and antibody sequences and PDB identities.
- All 678 publisher-test structures and metadata are sealed in an AES-256-GCM vault; the encryption key is protected with Windows user-scoped DPAPI. The source unsealed tar and temporary raw download parts were deleted.
- Neither publisher-test structures, sequences, nor labels have been used for model training or selection.
- Private Kaggle FIT source: `deveshwarnaskar/v65-vhh-fit-20261027`; independent VALIDATION dataset: `deveshwarnaskar/v65-vhh-validation-20261027`. Only FIT is attached to training.

## Pilot and model
- Kaggle notebook: https://www.kaggle.com/code/deveshwarnaskar/v65-vhh-structural-recovery-one-hour-blinded-pilot
- Original strict-loaded pretrained ByProt ProteinMPNN-CMLM encoder and decoder, four backbone atoms per residue, target sequence visible and binder native amino-acid tokens unknown to CMLM initialization.
- Frozen pretrained ESM-2 8M; trainable graph adapter inserted after ESM layer 1, corrected native-sequence logits, matched mean-aggregation and GATv2 variants.
- Only FIT native VHH residue labels supervise training. Model initialization and graph messages use target sequence, solved protein complex geometry, pretrained CMLM structure features, and CMLM-predicted binder tokens.
- First approved GPU pilot capped at 3,450 seconds, seed 7, matched time budgets and saved checkpoints. Subsequent training requires new approval.
- Training notebook enforces a single approved Kaggle FIT mount with pinned file checksums and refuses any other input, including validation.

## Interpretation and status
- Full-sequence native recovery and interface-residue native recovery are machine-learning prediction metrics, **not binding affinity**, experimental potency, new binder generation, or functional validation.
- Coordinate-qualified results and a one-complex CPU forward/backward smoke passed for both graph variants.
- Original final holdouts and negative experiments on earlier branches remain unchanged.
- No publication or novelty claim until independent comparison, clustered confidence intervals, reproducibility and published-prior-art audit.
- Validation is deferred to a separate process using the training checkpoints; final test remains inaccessible until explicit authorization.