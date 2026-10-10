# V19 reference-conditioned kernel — corrected Myo3 SH3 distribution/weight-tied confirmation freeze — 2026-10-10

**Status: FROZEN BEFORE MODEL FIT OR PERFORMANCE SCORING. Novelty claim: NONE. Original final holdout: SEALED.**

This is an outcome-blind input-integrity correction to the aborted two-domain SH3 freeze. No q model has been fit and no model-performance metric has been inspected. The first freeze is preserved unchanged.

## Correction and independent source

Use only the native `MYO3 / Myo3` background from Dibyachintan et al. 2025 (`Landrylab/Dibyachintan_et_al_2024` commit `f6fbf472f0a23708d8771f00e1d1e17a5247107a`). Its 59-residue DMS WT sequence maps exactly to frozen crystal structure 1RUW chain A at resolved-residue offset 2.

Exclude Myo5 entirely because the locked 1YP5 coordinates contain only 58 residues and failed the original pre-fit integrity gate. Do not impute or drop the missing Myo5 residue.

Expected corrected assay geometry:
- 1 independent SH3 domain family member (Myo3)
- 59 positions
- 19 measured non-WT canonical candidates per position
- 8 held-out-able physical partner contexts
- 1121 exact non-WT substitutions
- 8,968 mutant-partner measurements
- 472 site-target candidate panels, each with all 19 measured non-WT candidates.

Any missing, duplicate, or noncanonical Myo3 panel aborts before training.

## Structural prior

Use official ProteinMPNN only:
- upstream `dauparas/ProteinMPNN` commit `8907e6671bfbfc92303b5f79c4b5e6ce47cdef57`
- vanilla `v_48_020.pt`
- backbone noise `0.0`
- seed `20261010`
- backbone-only conditional probabilities (`conditional_probs_only=1`, `conditional_probs_only_backbone=1`)
- PDB 1RUW SHA256 `719da9e85fa1c74fef99bfe80d8dd0d3b97feed19c06bea4cf7527835a301bd8`
- map DMS positions 1..59 to 1RUW chain-A resolved residues 3..61 (zero-based resolved offset 2).

Use only the canonical 20 amino-acid states from ProteinMPNN and renormalize after excluding any X/noncanonical state. `P0` is frozen and target-independent.

## Frozen representation

Use frozen ESM-2 8M layer 6.
- Myo3: residue embeddings for the exact 59-aa DMS WT sequence.
- partners: the exact pinned S. cerevisiae UniProt TSV SHA256 `424a0d69d9cc11af20ab70bcdb7d7f5bef94a742fead18173eee58f43f980a30`.
- partner sequence embedding: deterministic non-overlapping 900-residue N-to-C chunks; mean-pool all layer-6 residue embeddings weighted by chunk residue count.
- outcome-free PCA: site features -> 16 dimensions; partner features -> 6 dimensions.

No motif/interface/outcome-based target subsequence selection.

## One weight-tied q model per fold

Architecture:
- context input 22 = 16 site + 6 target
- `Linear(22,64)` + tanh
- shared 16-d amino-acid embedding for reference and candidate
- `Linear(96,32)` + tanh
- scalar ordered transition output
- exact gauge `q(w->w)=0`.

Optimization:
- deterministic seed `20261010 + fold`
- Adam, lr `1e-3`, weight decay `1e-4`
- 20 epochs
- panel batch size 32
- no early stopping or hyperparameter search
- no auxiliary target-choice head.

Training loss is within-panel centered MSE between all 19 measured Myo3 `dF` values and the 19 mutation log-odds from the same normalized candidate kernel `K=softmax(log P0+q)`.

## Frozen partner folds

Alphabetical round-robin four-fold split:
- fold 0: `Aim21`, `Lsb3`
- fold 1: `Arc18`, `Osh2`
- fold 2: `Bbc1`, `Pan1`
- fold 3: `Bzz1`, `Srv2`.

Each fold trains on six partner identities and evaluates two unseen partner identities at all 59 Myo3 positions. Mutation rows are never randomly split.

## Weight-tied arms

Every evaluation arm uses the same trained q weights:
- **K**: `softmax(log P0 + q(site,target,w->a))`
- **Q**: `softmax(q(site,target,w->a))`
- **P0**: frozen ProteinMPNN prior only
- **K_meanT**: same q weights with held-out target feature replaced by the mean feature of the six training targets, then `softmax(log P0+q)`.

No arm is separately trained.

## Metrics and bootstrap

Per held-out site-target panel, evaluate all 19 measured non-WT candidates using log probability.

Primary metric: Spearman correlation across the 19 candidate amino acids with measured `dF`.

Also report centered RMSE, top-1 measured-best recovery, top-3 measured-best recovery, panel macro and per-target macro.

Use deterministic 20,000-repeat stratified panel bootstrap with seed `20261010`: within each target resample its 59 site panels with replacement, average within target, then average all eight targets equally. Report 95% percentile CIs for K itself, `K-P0`, `K-Q`, and `K-K_meanT`.

## Frozen survival rule

The exact V19 reference-conditioned candidate survives this corrected independent SH3 confirmation only if **all** pass:
1. K panel-macro Spearman is positive and bootstrap 95% lower bound `>0`.
2. `K-P0` bootstrap 95% lower bound `>0`.
3. `K-K_meanT` bootstrap 95% lower bound `>0`.
4. `macro(K) >= macro(Q)-0.01`.
5. K beats P0 on per-target macro Spearman for at least 5 of 8 held-out targets.
6. Kernel invariants: max row-sum error <= `1e-6`, q diagonal exactly 0, log-odds identity error <= `1e-6`.

No threshold, fold, model width, epoch count, loss, target sequence choice, or structure may change after performance is observed. A fail is preserved and stops this exact candidate. Do not retune SH3, JUN, or bZIP54 to rescue it.

## Interpretation

A pass is independent-family, full-candidate-panel, held-out-target evidence for the weight-tied mechanism. It is not proof of worldwide novelty or wet-lab design success. A fail rejects the exact candidate under this preregistered confirmation. The original project validation/final holdout remains sealed.
