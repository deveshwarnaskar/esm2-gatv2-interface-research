# V19 reference-conditioned kernel — Myo3 SH3 common-complete-58 weight-tied confirmation freeze — 2026-10-10

**Status: FROZEN BEFORE MODEL FIT OR PERFORMANCE SCORING. Novelty claim: NONE. Original final holdout: SEALED.**

This is a second outcome-blind source-QC correction. The preceding Myo3 protocol stopped before ESM feature construction or q fitting because the pinned processed source omits the same mutation key (position 59 K->Y) for seven of eight targets. No model-performance metric has been observed.

## Frozen complete-site intersection

Use only Myo3 positions **1..58** for **all eight targets**, including Osh2. Position 59 is excluded globally; its available Osh2 measurement is not used.

This yields exactly:
- 58 Myo3 SH3 sites
- 19 measured non-WT canonical candidates/site
- 8 partner contexts
- 1102 exact substitutions/target
- 8,816 mutant-partner measurements
- 464 held-out site-target candidate panels.

The source remains `Landrylab/Dibyachintan_et_al_2024` commit `f6fbf472f0a23708d8771f00e1d1e17a5247107a`, native background `MYO3/Myo3`, field `dF`. No source value is reinterpreted as Kd or ddG.

## Structural prior and representation

All prior locks are unchanged:
- official `dauparas/ProteinMPNN` commit `8907e6671bfbfc92303b5f79c4b5e6ce47cdef57`
- vanilla `v_48_020.pt`, backbone noise 0, seed 20261010
- backbone-only conditional probabilities
- 1RUW SHA256 `719da9e85fa1c74fef99bfe80d8dd0d3b97feed19c06bea4cf7527835a301bd8`
- DMS positions 1..58 map to 1RUW chain-A resolved residues 3..60.

Use frozen ESM-2 8M layer 6. Myo3 site features are positions 1..58. Partner features use the pinned UniProt TSV SHA256 `424a0d69d9cc11af20ab70bcdb7d7f5bef94a742fead18173eee58f43f980a30`, deterministic non-overlapping 900-aa chunks, residue-count-weighted mean pooling. Outcome-free PCA remains site 16 dimensions and target 6 dimensions.

## Model, optimization, and folds

Unchanged from the previous freeze:
- one q model/fold, context 22 -> 64, shared 16-d AA embeddings, transition hidden 32, scalar q output, q(w->w)=0
- Adam lr 1e-3, weight decay 1e-4, 20 epochs, panel batch 32
- no early stopping, hyperparameter search, or auxiliary target-choice head
- within-panel centered MSE on the 19 mutation log-odds from the same normalized K.

Four held-out-partner folds remain exactly:
- fold 0: Aim21, Lsb3
- fold 1: Arc18, Osh2
- fold 2: Bbc1, Pan1
- fold 3: Bzz1, Srv2.

## Weight-tied arms

All arms use the same trained q weights:
- K = softmax(log P0 + q(site,target,w->a))
- Q = softmax(q(site,target,w->a))
- P0 = frozen ProteinMPNN prior
- K_meanT = same q weights with the held-out target feature replaced by the mean of the six training-target features.

No arm is independently initialized or trained.

## Metrics, bootstrap, and survival rule

Primary panel metric is Spearman across all 19 measured non-WT candidates. Also report centered RMSE, top-1 and top-3 measured-best recovery, panel macro, and per-target macro.

Use deterministic 20,000-repeat stratified bootstrap with seed 20261010. Within each target resample its **58** site panels with replacement, average within target, then average all eight targets equally.

The exact candidate survives only if all unchanged checks pass:
1. K macro Spearman positive and its bootstrap 95% lower bound >0.
2. K-P0 bootstrap 95% lower bound >0.
3. K-K_meanT bootstrap 95% lower bound >0.
4. macro(K) >= macro(Q)-0.01.
5. K beats P0 on per-target macro Spearman for at least 5 of 8 targets.
6. kernel row-sum error <=1e-6, q diagonal exactly 0, log-odds identity error <=1e-6.

No threshold or protocol component may change after performance is observed. A fail is preserved and stops this exact candidate. A pass is independent-family weight-tied evidence, not proof of worldwide novelty or prospective wet-lab binder success.
