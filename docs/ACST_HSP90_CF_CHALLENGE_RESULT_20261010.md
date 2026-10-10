# Independent ACST Hsp90/CF challenge — result

**Formal status: FAIL. ACST superiority over standard SVD completion: FAIL. Mechanism-level novelty: NONE. Original protected final holdout remained SEALED.**

Own branch: `research/acst-fourth-family-cf-challenge-20261010`. Freeze committed/pushed at `08257cfe4386ff62f008a9c763b01f5d2468fe67` before scoring; the published runner was fetched back and verified. No frozen implementation, thresholds, cohorts, or model grids changed after outer outcomes. All 54 initial remote heads were inspected before any work. V27/V28/V29, PR #5/#6, V8, and previous positive/negative results were not modified.

## Data and scope

Author source: Flynn et al., https://doi.org/10.7554/eLife.53810, accession PRJNA593726. Yeast Hsp90/Hsp82 measured in Standard, Nitrogen Depletion, Salt, Ethanol, Diamide and 37°C. These are distinct growth environments, not binding-partner affinity measurements. Standard replicates were averaged into one context.

Raw sources:

- https://cdn.elifesciences.org/articles/53810/elife-53810-fig1-data1-v2.xlsx — SHA256 `8dcee7489a1b76e9dfc15f240e25bb4fde493e3bf4563d55119e10b4002ee8bf`, 4,855,349 bytes.
- https://cdn.elifesciences.org/articles/53810/elife-53810-fig2-data1-v2.xlsx — SHA256 `dd7a1e6329a33833e3479eee994aba1078214714398e722c7cfdc0337fa80e2b`, 11,176,924 bytes.

Cohort: 9,880 shared canonical substitutions across 520 complete positions. Stops/synonymous rows and nonfinite rows excluded; every retained position has all 19 alternatives in every context. No duplicate or exact affine-copy contexts. Cohort hash: `f1e3d8f45930e236b3cdc4e4cd7269a5a922dd3c1064f4cecd998de410e93e5e`. Exact cohort/QC rules and position list are in the freeze and `data_admission.json`. Ubiquitin was a provisional search candidate with unresolved outcome-table retrieval; it was not frozen or scored, and no scored dataset was silently replaced.

## Protocol

Six leave-one-context-out folds. Each outer fold uses five complete sibling profiles and reveals one training-selected position panel (19 target measurements); the other 519 positions/9,861 mutations are query-only. Selection is based solely on sibling-profile variance. All expert/hyperparameter choices use inner leave-one-training-context-out validation, recomputing calibration selection without the inner held-out context. ACST uses unchanged V27 consensus/nearest/KNN/softmax/ridge candidates; all five baseline families and standard truncated-SVD fold-in use identical access.

Primary metric: within-position Spearman, equally averaged over 519 query positions, then six contexts. Context-cluster bootstrap: 20,000 paired draws, seed 20261010. Secondary context-stratified position bootstrap: 2,000 draws, seed 20261011; conditional precision only, not the primary gate. Full frozen equations, grids, constant-panel/tie rules and reproducible command are in `docs/ACST_HSP90_CF_CHALLENGE_FREEZE_20261010.md`.

## All macro metrics and primary 95% bootstrap CIs

Each cell is mean [lower, upper]. Lower RMSE is better; other metrics higher is better. These CIs are the preregistered six-context bootstrap.

| Arm | Position Spearman | Landscape Spearman | Centered RMSE | Top1 | Top3 overlap | Top50 overlap |
|---|---|---|---|---|---|---|
| ACST | 0.267724 [0.241758, 0.292486] | 0.401972 [0.367571, 0.435617] | 0.151545 [0.109052, 0.202998] | 0.118176 [0.107900, 0.129094] | 0.245344 [0.233890, 0.260009] | 0.030000 [0.013333, 0.046667] |
| CONSENSUS | 0.274578 [0.240877, 0.308543] | 0.409515 [0.364946, 0.453293] | 0.152573 [0.112674, 0.199836] | 0.116249 [0.106615, 0.126525] | 0.244594 [0.230358, 0.258938] | 0.023333 [0.013333, 0.033333] |
| NEAREST | 0.241654 [0.197065, 0.286243] | 0.368060 [0.305746, 0.430374] | 0.150279 [0.095452, 0.213646] | 0.114644 [0.107258, 0.121708] | 0.247377 [0.226397, 0.269214] | 0.033333 [0.006667, 0.060000] |
| KNN | 0.274578 [0.240877, 0.308543] | 0.409515 [0.364946, 0.453293] | 0.152573 [0.112674, 0.199836] | 0.116249 [0.106615, 0.126525] | 0.244594 [0.230358, 0.258938] | 0.023333 [0.013333, 0.033333] |
| SOFTMAX | 0.270867 [0.242302, 0.301785] | 0.405746 [0.366837, 0.444344] | 0.151405 [0.109732, 0.200865] | 0.118176 [0.106615, 0.130700] | 0.243417 [0.233890, 0.254228] | 0.023333 [0.013333, 0.033333] |
| RIDGE | 0.269990 [0.241430, 0.297512] | 0.404507 [0.364705, 0.442775] | 0.152015 [0.110166, 0.201985] | 0.118818 [0.107900, 0.130700] | 0.244701 [0.230036, 0.261186] | 0.030000 [0.013333, 0.046667] |
| SVD_CF | 0.269997 [0.241512, 0.297480] | 0.404283 [0.364737, 0.442126] | 0.152288 [0.110237, 0.202740] | 0.118497 [0.106615, 0.131350] | 0.245237 [0.229929, 0.262578] | 0.026667 [0.013333, 0.043333] |

## All paired metric differences and 95% CIs

| Comparison | Position Spearman | Landscape Spearman | Centered RMSE | Top1 | Top3 overlap | Top50 overlap |
|---|---|---|---|---|---|---|
| ACST_minus_CONSENSUS | -0.006854 [-0.016793, 0.002441] | -0.007544 [-0.018397, 0.003104] | -0.001028 [-0.006425, 0.003511] | 0.001927 [0.000321, 0.003854] | 0.000749 [-0.005138, 0.006316] | 0.006667 [0.000000, 0.020000] |
| ACST_minus_SVD_CF | -0.002272 [-0.008556, 0.001833] | -0.002312 [-0.010538, 0.002939] | -0.000743 [-0.004306, 0.002032] | -0.000321 [-0.002890, 0.001606] | 0.000107 [-0.003961, 0.004603] | 0.003333 [0.000000, 0.010000] |
| SVD_CF_minus_CONSENSUS | -0.004582 [-0.012576, 0.001333] | -0.005232 [-0.015474, 0.001319] | -0.000285 [-0.002955, 0.002691] | 0.002248 [-0.000642, 0.005138] | 0.000642 [-0.002462, 0.004603] | 0.003333 [-0.010000, 0.020000] |

## Every outer context and selected operator

| Held-out context | Probe position | ACST chosen | SVD chosen (rank, lambda; 0=full) | ACST position rho | Consensus position rho | SVD position rho |
|---|---|---|---|---|---|---|
| Standard | 611 | ['FULL_RIDGE', 100.0] | [2, 100.0] | 0.283392 | 0.280955 | 0.283430 |
| Nitrogen Depletion | 611 | ['FULL_RIDGE', 100.0] | [2, 100.0] | 0.265994 | 0.265689 | 0.265835 |
| Salt | 611 | ['SOFTMAX', 10.0] | [3, 100.0] | 0.222013 | 0.217231 | 0.218068 |
| Ethanol | 476 | ['SOFTMAX', 0.1] | [1, 100.0] | 0.232182 | 0.232077 | 0.233111 |
| Diamide | 102 | ['SOFTMAX', 10.0] | [2, 10.0] | 0.289941 | 0.316148 | 0.306839 |
| 37C | 611 | ['FULL_RIDGE', 0.1] | [3, 0.1] | 0.312825 | 0.335368 | 0.312696 |

All restricted-family selections, inner scores, support mutation identities, per-context secondary metrics and conditional position-bootstrap intervals are preserved in `results/acst_hsp90_cf_challenge_20261010/result.json`.

## Formal frozen gate

| Requirement | Decision |
|---|---|
| absolute_lower_positive | PASS |
| paired_gain_at_least_0_01 | FAIL |
| paired_lower_positive | FAIL |
| at_least_5_of_6_context_wins | FAIL |
| support_query_and_source_qc | PASS |

ACST beat consensus on 4/6 contexts, below the frozen minimum 5/6. ACST–consensus mean is negative and its CI crosses zero; the minimum +0.01 gain and strictly positive CI criteria both fail. Formal result is **FAIL**, regardless of small secondary improvements. Top1 rises slightly and its paired CI is positive, but secondary endpoints cannot rescue the primary gate. This does not establish significant inferiority: the primary difference CI also includes zero.

ACST–SVD completion is -0.002272 [-0.008556, 0.001833]. Thus neither a +0.01 margin nor a positive paired lower CI is established: empirical distinction gate **FAIL**. Failure to establish superiority is not a formal equivalence test.

## Mechanism-level conclusion

The full-span SVD fold-in predictor equals the ACST source-ridge predictor after orthogonal reparameterization: R=UZ, target coefficients w=Uz, ||w||=||z|| within the source span. Any coefficient outside that span changes neither support fit nor prediction and ridge shrinks it to zero. The maximum numerical outer discrepancy across all five ridge penalties was `5.329070518200751e-15`. Synthetic tests also establish the identity. Nearest/KNN/softmax are standard neighborhood collaborative filtering. Therefore ACST retains **no new mathematical-operator distinction** over ordinary CF/regularized completion. The new benchmark provides no empirical superiority to standard SVD completion either.

The defensible contribution remains the biological access problem and carefully controlled evaluation of sparse experimental context calibration. SH3 positives and all JUN/KRAS/concurrent-system results remain unchanged. Hsp90 adds a clean independent-family negative result, showing that a single high-variance 19-measurement panel and nested source weighting need not improve on zero-target consensus. Six environmental contexts are not six independent proteins or laboratories; they do not demonstrate de-novo binder success or universal transfer. No post-hoc diagnosis was promoted into a causal mechanism.

## Verification

Focused tests: 10 passed. Full repository suite: 227 passed, 3 existing explicit opt-in external-data/checkpoint tests skipped. The first reconstruction-only run missed an inherited tracked authorization config; fetching that exact pinned file restored the complete suite. No inherited code or test was changed to make it pass. The external PINDER/weights opt-ins were not enabled; original protected data remained sealed.

Post-scoring audit verifies every frozen file SHA256 unchanged, six folds, exact 19/9,861 access counts, zero overlap, and every reported macro metric recomputed from preserved fold metrics. `pre_scoring_verification.json` and `post_scoring_verification.json` contain runtime versions, hashes and full test output. No new neural training was performed. Results are committed without tuning or silently switching the dataset.
