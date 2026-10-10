# V19 reference-conditioned transition-kernel successor — result — 2026-10-10

**Status: `V19_REFERENCE_CONDITIONED_KERNEL_PASS`. Architecture-candidate status: ADVANCE. Novelty claim: NONE. V8 confirmation and original project validation/final holdout remain SEALED.**

The protocol was frozen before fit. The gate used the same pinned bZIP54 development cohort as the corrected direct V19 gate: **4,717** exact canonical single-AA mutation panels, each measured across all **54** partners, with six whole-bait held-out folds and the same frozen ESM-2 8M representations.

## Primary result

Bait-macro target-profile Spearman (higher is better):

- B unconstrained scalar ordered-transition scorer: **0.20391127667519063**
- C original direct V19 normalized state-potential model: **0.18216243323007505**
- K reference-conditioned normalized transition kernel: **0.21296028905423828**

K therefore exceeded C by **+0.030797855824163226** and exceeded scalar B by **+0.009049012379047632**.

The deterministic 20,000-bait bootstrap for K-C had 95% CI **[+0.006204218008247878, +0.05558141021825078]**, entirely above zero. K beat C in **67.65%** of held-out baits. K-B bootstrap mean was +0.009049 with 95% CI **[-0.019030397289502315, +0.03844504045864937]**; the frozen rule only required K to be within 0.01 of B or exceed it, which K satisfied by exceeding B in the macro mean.

Centered-profile RMSE was B **0.8038595958667643**, C **0.8006712618996116**, K **0.790702388567083**. Descriptive measured-top-target top-1 was B 0.022465, C 0.024285, K 0.015210.

All five frozen advancement checks passed:

1. K >= C + 0.01: PASS.
2. K within 0.01 of B or exceeds B: PASS; K exceeded B by +0.009049.
3. K-C bootstrap lower bound > 0: PASS; lower bound +0.006204.
4. K beats C in >=60% held-out baits: PASS; 67.65%.
5. Kernel algebra/numerical sanity: PASS.

Kernel numerical sanity across deterministic sampled contexts: maximum row-sum error **2.384185791015625e-07**, diagonal-gauge error **0.0**, and maximum error in the exact identity `log K(m|w)-log K(w|w) = delta_log_P0 + q(w->m)` **7.152557373046875e-07**.

Trainable parameter count for K was **7,840**.

## Architecture interpretation

The result closes the representational bottleneck that caused direct V19 to miss its frozen gate. The useful target-specific signal is not forced into an absolute amino-acid state potential. Instead, the current/reference residue `w` selects a row of a learned directed transition field and the generator samples from

`K_i(a|w,B,T) = softmax_a[log P0_i(a|B) + q_i(w->a|B,T)]`.

The same normalized kernel is both the generation operator and the source of mutation log-odds used by the experimental supervision. No separate target classifier or detached reward head is needed.

This is now the **primary architecture candidate**. It is not yet a proved novel architecture because the exact conjunction still requires a full-text/code prior-art audit and an independent-family confirmation. The bZIP54 result is a mechanism-development pass, not evidence of prospective wet-lab binder success.

Raw result: `results/v19_reference_transition_kernel_20261010/result.json`.
