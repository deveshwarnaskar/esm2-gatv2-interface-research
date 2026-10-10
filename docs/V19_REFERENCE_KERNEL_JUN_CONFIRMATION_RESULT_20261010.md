# V19 reference-conditioned transition kernel — JUN independent-source confirmation result — 2026-10-10

**Status: `V19_REFERENCE_KERNEL_JUN_CONFIRMATION_FAIL` under the frozen replication rule. Novelty claim: NONE. V8 confirmation and original project validation/final holdout remain SEALED.**

The frozen JUN confirmation used Bendel et al. 2024 direct `fitness`, 294 complete canonical single-AA JUN substitutions measured across all 52 physical partner contexts, and six held-out target folds.

Primary mutation-macro target-profile Spearman:

- B scalar ordered-transition scorer: **0.6023580066947413**
- C original V19 state-potential model: **0.5475704567541303**
- K reference-conditioned transition kernel: **0.5810212180110139**

K beat C by **+0.033450761256883704**. The deterministic 20,000-mutation bootstrap for K-C had 95% CI **[+0.021246220710506428, +0.04596304394773782]**, fully above zero.

K nevertheless trailed B by **-0.021336788683727462**, with bootstrap 95% CI **[-0.026179711964150743, -0.01643579257099665]**. The frozen rule required K to be within 0.01 of B or exceed B, so this check failed. K beat C in only **3/6** target folds; the frozen rule required at least 4/6, so that check also failed.

Centered-profile RMSE: B **0.30289412041505176**, C **0.32406394680341083**, K **0.317997083067894**. Descriptive top-1: B **0.579932**, C **0.566327**, K **0.457483**.

Kernel sanity passed: maximum row-sum error **2.384185791015625e-07**, diagonal gauge **0.0**, and maximum exact log-odds identity error **5.960464477539062e-07**.

## Interpretation

This is a real replication failure under the preregistered rule and must remain recorded. However, the failure does **not** show that K lost all target-specific signal: K significantly exceeded the original absolute-state V19 model C on this independent experimental source. The remaining gap is to the unconstrained scalar ordered-transition scorer B.

There is also an identifiability issue in using this JUN endpoint to compare B and K: for observed off-diagonal substitutions, B and K use the same ordered `(w,m)` pair-conditioned functional class and the same measured loss; K additionally interprets that field as a normalized 20-AA row distribution. With different deterministic seeds, the B-vs-K gap can include optimizer/initialization variance rather than a representational difference. The frozen result is not rerun with a different seed. A stronger next confirmation must test the actual **candidate-amino-acid distribution/refinement behavior** or use a weight-tied conversion, rather than treating two independently initialized copies of the same off-diagonal scorer as distinct representational classes.

Therefore: preserve the bZIP54 K mechanism pass, preserve this JUN replication failure, do not claim cross-family validation, and do not retune the JUN endpoint.

Raw result: `results/v19_reference_kernel_jun_confirmation_20261010/result.json`.
