# V19 reference-conditioned kernel — SH3 distribution/weight-tied confirmation freeze — 2026-10-10

**Status: FROZEN BEFORE MODEL FIT OR PERFORMANCE SCORING. Novelty claim: NONE. Original final holdout: SEALED. PR #5, PR #6, V8 confirmation, bZIP54 pass, JUN confirmation failure, and all prior negative gates remain unchanged.**

## Question

The bZIP54 reference-conditioned kernel passed its frozen development gate, while the independent JUN confirmation formally failed even though K > C. JUN also exposed an identifiability defect: the scalar ordered-transition control B and K used essentially the same observed off-diagonal `(w,m)` functional class but were independently initialized and optimized.

This experiment removes that confound. It fits **one and only one ordered transition field `q` per fold** and derives every comparison distribution from those exact same fitted weights. It tests candidate-amino-acid ranking on a genuinely independent, dense substitution source.

The architecture under test remains:

`K_i(a | w,B,T) = softmax_a[log P0_i(a|B) + q_i(w -> a | B,T)]`

with mutation supervision through the same kernel:

`D_K(w->m,T) = log K_i(m|w,B,T) - log K_i(w|w,B,T)`.

No auxiliary classifier, detached reward head, independently initialized B arm, or post-result retuning is permitted.

## Independent source lock

Use Dibyachintan et al., *Nature Communications* 2025, DOI `10.1038/s41467-025-56597-0`, public analysis repository:

- repository: `Landrylab/Dibyachintan_et_al_2024`
- exact source commit: `f6fbf472f0a23708d8771f00e1d1e17a5247107a`
- processed measurement directory: `datasets/dms_functional_score`
- eight partner identities, fixed alphabetically: `Aim21, Arc18, Bbc1, Bzz1, Lsb3, Osh2, Pan1, Srv2`
- primary experimental field: source `dF`
- source semantics remain a source-scaled functional interaction effect; it is **not** renamed Kd or ddG.

Use only the two **native SH3 backgrounds**:
- `MYO3 / Myo3`
- `MYO5 / Myo5`

The swapped locus/domain backgrounds are excluded prospectively because the structural prior is locked to the native Myo3 and Myo5 SH3 crystal backbones. Do not add them after results.

Expected native assay geometry before any model fit:
- 2 SH3 domains
- 59 positions/domain
- 19 non-WT canonical amino acids/position
- 8 partner contexts
- 1121 exact non-WT substitutions/domain
- 17,936 native mutant-partner measurements total
- 944 site-target candidate panels, each containing all 19 measured non-WT candidates.

Any missing/duplicate/noncanonical native panel aborts the experiment before training.

## Structural prior lock

Use **official ProteinMPNN**, not a reimplementation:

- upstream repository: `dauparas/ProteinMPNN`
- exact commit: `8907e6671bfbfc92303b5f79c4b5e6ce47cdef57`
- checkpoint: vanilla `v_48_020.pt`
- backbone noise: `0.0`
- ProteinMPNN RNG seed: `20261010`
- requested probability mode: backbone-only conditional probabilities (`conditional_probs_only=1`, `conditional_probs_only_backbone=1`)
- canonical 20-AA probabilities only; exclude any noncanonical/X state and renormalize if required.

Pinned crystal inputs:
- Myo3 SH3: PDB `1RUW`, SHA256 `719da9e85fa1c74fef99bfe80d8dd0d3b97feed19c06bea4cf7527835a301bd8`
- Myo5 SH3: PDB `1YP5`, SHA256 `1a1826cbc985c29fadfffd77bb43e71cc2b6dbfdf5ddf62c65f454c0bf9445d7`

Before model fit, reconstruct the 59-residue DMS WT sequence for each domain and require an exact, order-preserving 59-residue mapping to the intended PDB SH3 chain/segment. If a full exact mapping cannot be established from these frozen structures, **abort this confirmation**. Do not substitute a different structure after seeing any assay or model performance.

`P0_i(a|B)` is the frozen ProteinMPNN 20-AA distribution at the mapped SH3 residue. It is target-independent and never updated.

## Frozen ESM-2 representation

Use frozen `esm2_t6_8M_UR50D`, layer 6.

For each 59-residue SH3 WT sequence, use residue embeddings at the DMS positions.

For each of the eight physical partner proteins, use the pinned S. cerevisiae UniProt sequence materialized before fit. The exact TSV SHA256 is:

`424a0d69d9cc11af20ab70bcdb7d7f5bef94a742fead18173eee58f43f980a30`.

Because some partners exceed the ESM-2 token limit, freeze deterministic embedding as non-overlapping **900-residue chunks from N to C terminus**. Mean-pool non-special-token layer-6 residue embeddings over all chunks, weighting by the number of residues in each chunk. No motif, interface, disorder, or outcome-based subsequence selection is allowed.

Apply deterministic, outcome-free PCA:
- SH3 site embeddings -> 16 dimensions
- partner embeddings -> 6 dimensions

PCA is fitted once on the full input-feature matrix because it uses no assay outcomes or fold labels.

## Model and optimization lock

One `q` model is fit per outer fold. Architecture:

- context input: `16 site + 6 target = 22`
- context projection: `Linear(22,64)` + `tanh`
- amino-acid embedding: 16 dimensions, shared for reference and candidate residues
- transition hidden: `Linear(64+16+16,32)` + `tanh`
- scalar ordered transition output
- gauge: `q(w->w)=0` exactly.

Optimization:
- seed: `20261010` plus deterministic fold offset only
- Adam
- learning rate `1e-3`
- weight decay `1e-4`
- epochs: `20`
- panel batch size: `32`
- no early stopping
- no hyperparameter search
- CPU-compatible execution
- no target-choice auxiliary head.

For each training `(domain, site, target)` panel, compute all 19 non-WT mutation log-odds from the same normalized K. Fit with **within-panel centered MSE** between the 19 predicted `D_K` values and the 19 measured `dF` values. Centering handles source-specific panel offsets; it does not convert `dF` into a probability or thermodynamic unit.

## Frozen held-out-target split

Partner identity is the held-out unit. There are four deterministic folds, using alphabetical partner order and round-robin assignment:

- fold 0: `Aim21`, `Lsb3`
- fold 1: `Arc18`, `Osh2`
- fold 2: `Bbc1`, `Pan1`
- fold 3: `Bzz1`, `Srv2`

Each fold trains on the other six partner identities and evaluates the two unseen partner identities on both native SH3 domains and all 59 sites. Mutation rows are never randomly split across train/test.

## Weight-tied evaluation arms

All arms below are computed from the **same trained q weights** in each fold. No arm is separately initialized or optimized.

1. **K** — candidate architecture: `softmax(log P0 + q(site,target,w->a))`.
2. **Q** — transition-only distribution: `softmax(q(site,target,w->a))`.
3. **P0** — frozen ProteinMPNN prior only.
4. **K_meanT** — target-ablation control using the same q weights, but replacing each held-out target feature with the mean feature of the six training targets for that fold: `softmax(log P0 + q(site,mean_train_target,w->a))`.

This is the identifiability test. K-versus-Q measures the effect of adding the frozen structural prior without changing q weights. K-versus-K_meanT measures the contribution of unseen target sequence context without changing q weights. K-versus-P0 measures the experimental target-conditioned refinement over the structural prior.

## Metrics

For every held-out `(domain, site, target)` panel, evaluate all 19 measured non-WT candidates using log probability under each distribution. Primary panel metric: Spearman correlation with measured `dF` across the 19 candidates.

Report:
- panel-macro Spearman
- per-target macro Spearman (mean over 118 domain-site panels)
- centered RMSE after centering the 19 values within each panel
- top-1 measured-best recovery
- top-3 measured-best recovery.

For comparisons, use deterministic `20,000`-repeat stratified panel bootstrap with seed `20261010`: within each of the eight targets resample its 118 panels with replacement, compute the target mean, then average targets equally. Report 95% percentile CIs for `K - P0`, `K - Q`, `K - K_meanT`, and K itself.

## Frozen survival rule

The exact candidate **survives this SH3 distribution/weight-tied confirmation only if all checks pass**:

1. K panel-macro Spearman is positive and its stratified bootstrap 95% lower bound is `> 0`.
2. `K - P0` bootstrap 95% lower bound is `> 0`.
3. `K - K_meanT` bootstrap 95% lower bound is `> 0`.
4. K is no worse than Q by more than the already-used `0.01` tolerance: `macro(K) >= macro(Q) - 0.01`.
5. K beats P0 on per-target macro Spearman for at least `5 of 8` held-out targets.
6. Kernel invariants pass: row sums within `1e-6`, exact zero q diagonal, and log-odds identity error within `1e-6`.

No threshold may be changed after model performance is observed. If any check fails, preserve the failure and stop this exact candidate; do not retune SH3 or reopen JUN/bZIP54 to rescue it.

## Interpretation boundaries

A pass would mean the reference-conditioned kernel survives a stronger independent-family, full-candidate-panel, weight-tied confirmation and can advance to manuscript-candidate integration/audit. It would **not** prove worldwide historical novelty, improved wet-lab binder success, affinity, specificity, or therapeutic efficacy.

A fail means the exact V19 reference-conditioned candidate does not survive the preregistered confirmation, even if individual descriptive metrics are positive.

The original CIGAT validation/final holdout remains sealed throughout.
