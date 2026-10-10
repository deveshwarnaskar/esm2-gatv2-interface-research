# V19 reference-conditioned kernel — independent SH3 complete-58 confirmation result — 2026-10-10

**FINAL STATUS FOR THIS FROZEN GATE: FAIL.**

**Novelty claim: NONE. Protected original final holdout: SEALED. PR #5, PR #6, V8 confirmation, bZIP54, JUN, and all prior negative checkpoints remain unchanged. Do not retune this SH3 gate or reopen JUN/bZIP54 to rescue V19.**

## Question tested

The V19 candidate was

`K_i(a | w,B,T) = softmax_a[log P0_i(a|B) + q_i(w -> a | B,T)]`,

where `P0` is a frozen official ProteinMPNN structural amino-acid prior and `q` is a target-aware ordered transition field conditioned on the current/reference residue. Mutation supervision enters through the same normalized 20-AA kernel:

`D_K(w->m,T) = log K_i(m|w,B,T) - log K_i(w|w,B,T)`.

The independent confirmation was designed to remove the JUN identifiability problem. Exactly one `q` model was fitted in each outer fold. K, transition-only Q, frozen P0, and target-ablated K_meanT were all derived from those same fitted q weights. No comparison arm was independently initialized or trained.

## Frozen lineage and source-integrity aborts

The full record is intentionally preserved.

1. `V19_REFERENCE_KERNEL_SH3_DISTRIBUTION_CONFIRMATION_FREEZE_20261010.md` froze a two-domain Myo3/Myo5 experiment before fitting.
2. That protocol aborted pre-fit because locked Myo5 structure 1YP5 contains only 58 resolved/deposited residues whereas the DMS WT domain contains 59. No alternate structure was substituted.
3. `V19_REFERENCE_KERNEL_SH3_MYO3_DISTRIBUTION_CONFIRMATION_FREEZE_20261010.md` then froze a Myo3-only correction before fitting.
4. Its first invocation aborted during source-key validation, before ESM feature construction or q fitting: seven of eight target files lacked the same position-59 K->Y row.
5. A score-blind key audit established that positions 1..58 are complete for all eight targets. `V19_REFERENCE_KERNEL_SH3_MYO3_COMPLETE58_CONFIRMATION_FREEZE_20261010.md` therefore froze the common-complete 58-site intersection, excluding position 59 globally, including the available Osh2 value.
6. Only after that freeze was committed and the focused tests passed was the model fitted and performance read.

These aborts are data-integrity checkpoints, not model failures and not permission to tune the eventual gate.

## Independent confirmation cohort

Source: Dibyachintan et al., *Nature Communications* (2025), DOI `10.1038/s41467-025-56597-0`; public analysis repository `Landrylab/Dibyachintan_et_al_2024`, exact source commit `f6fbf472f0a23708d8771f00e1d1e17a5247107a`.

Frozen native background: `MYO3 / Myo3`.

- 58 common-complete SH3 sites
- 8 physical partner contexts: Aim21, Arc18, Bbc1, Bzz1, Lsb3, Osh2, Pan1, Srv2
- 19 measured non-WT canonical candidates per site-target panel
- 464 held-out site-target panels
- 8,816 mutant-partner measurements
- source response: `dF`, retained with its original functional-score semantics

Official structural prior:

- `dauparas/ProteinMPNN` commit `8907e6671bfbfc92303b5f79c4b5e6ce47cdef57`
- vanilla `v_48_020.pt`
- 1RUW backbone SHA256 `719da9e85fa1c74fef99bfe80d8dd0d3b97feed19c06bea4cf7527835a301bd8`
- official backbone-only conditional-probability output SHA256 `692191c8a609895b625a3f20841ef0b766a2c2f3a44f64f509e5ce454eed7021`
- DMS sites 1..58 map to 1RUW chain-A resolved residues 3..60.

Frozen representation: ESM-2 `esm2_t6_8M_UR50D`, layer 6; 16-dimensional outcome-free site PCA and 6-dimensional outcome-free partner PCA. Long partner sequences were embedded in deterministic non-overlapping 900-residue chunks and pooled by residue count.

## Held-out-target folds

- fold 0: Aim21, Lsb3
- fold 1: Arc18, Osh2
- fold 2: Bbc1, Pan1
- fold 3: Bzz1, Srv2

Each fold trained on six complete partner identities and evaluated two unseen partner identities. Mutation rows were never randomly divided across train and test.

## Weight-tied arms

All arms use the same q weights within each fold:

- **K**: `softmax(log P0 + q(site,target,w->a))`
- **Q**: `softmax(q(site,target,w->a))`
- **P0**: frozen ProteinMPNN structural prior
- **K_meanT**: same q weights, with each held-out target feature replaced by the mean feature of the six training targets.

Trainable q parameters per fold: **4,929**.

## Results

| Arm | Panel-macro Spearman | Centered RMSE | Top-1 best-AA recovery | Top-3 best-AA recovery |
|---|---:|---:|---:|---:|
| K | **0.322089** | 0.629136 | 0.278017 | 0.523707 |
| P0 | **0.347837** | 0.878668 | 0.254310 | 0.450431 |
| K_meanT | **0.332906** | 0.601395 | 0.278017 | 0.525862 |
| Q | **-0.182675** | 0.593022 | 0.051724 | 0.127155 |

The primary candidate K is genuinely predictive on unseen partner identities, but its rank signal is weaker than the frozen ProteinMPNN prior and weaker than the same-q target-ablated K_meanT arm.

### Frozen stratified bootstrap

20,000 repeats; seed `20261010`; resampling 58 site panels within each target and averaging the eight target identities equally.

| Contrast | Mean | 95% percentile CI | Frozen implication |
|---|---:|---:|---|
| K | +0.322089 | [+0.296499, +0.346835] | positive predictive signal: PASS |
| K - P0 | **-0.025749** | **[-0.042094, -0.009415]** | structural-prior improvement gate: FAIL |
| K - Q | +0.504764 | [+0.465094, +0.544223] | K strongly rescues Q through P0; descriptive |
| K - K_meanT | **-0.010817** | **[-0.017797, -0.003739]** | target-conditioning contribution gate: FAIL |

K beat P0 in per-target macro Spearman for only **2 of 8** target identities; the frozen requirement was at least 5 of 8.

Per-target macro Spearman:

| Target | K | P0 | K_meanT | Q |
|---|---:|---:|---:|---:|
| Aim21 | 0.366455 | 0.366394 | 0.370690 | -0.175953 |
| Arc18 | 0.367060 | 0.373654 | 0.374894 | -0.200212 |
| Bbc1 | 0.321476 | 0.303267 | 0.330067 | -0.112250 |
| Bzz1 | 0.220206 | 0.254446 | 0.227374 | -0.152208 |
| Lsb3 | 0.301633 | 0.366183 | 0.311555 | -0.206564 |
| Osh2 | 0.334029 | 0.368270 | 0.342892 | -0.233757 |
| Pan1 | 0.312795 | 0.349093 | 0.336207 | -0.176770 |
| Srv2 | 0.353055 | 0.401391 | 0.369570 | -0.203690 |

## Frozen checks

| Check | Result |
|---|---|
| K positive with bootstrap lower bound > 0 | PASS |
| K-P0 bootstrap lower bound > 0 | **FAIL** |
| K-K_meanT bootstrap lower bound > 0 | **FAIL** |
| K no worse than Q by >0.01 | PASS |
| K beats P0 for >=5/8 targets | **FAIL (2/8)** |
| kernel numerical invariants | PASS |

Kernel sanity:

- maximum normalized-row sum error: `2.384185791015625e-07`
- maximum absolute q self-transition after gauge: `0.0`
- maximum log-odds identity error: `6.631016731262207e-07`

## Decision

**V19 reference-conditioned normalized transition kernel does not survive the preregistered independent SH3 confirmation. Stop this exact candidate. Do not retune it on SH3, JUN, or bZIP54.**

The important mechanistic result is stronger than a generic replication failure:

1. **P0 carries the useful amino-acid ranking signal.** Frozen ProteinMPNN alone reaches Spearman 0.347837, above K at 0.322089.
2. **The learned ordered transition field is not a useful standalone candidate distribution here.** Q is negatively ranked at -0.182675.
3. **Adding q to P0 degrades rank performance with a confidence interval entirely below zero.** This rejects the proposed refinement benefit on this independent family.
4. **Actual held-out target conditioning is worse than replacing the target with the training-target mean using the exact same q weights.** This rejects the proposed target-specific contribution in the weight-tied identifiability test.
5. K's positive absolute performance therefore cannot be interpreted as evidence that the V19 target-conditioned ordered field learned a useful refinement mechanism; the structural prior is the dominant source of the positive rank signal.

This result does not say that all target-aware protein design is impossible, nor that every future architecture must fail. It rejects this exact frozen V19 realization under the independent full-candidate, held-out-target, weight-tied test.

Raw machine-readable result: `results/v19_reference_kernel_sh3_myo3_confirmation_20261010/result.json`.
