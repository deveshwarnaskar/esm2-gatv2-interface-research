# Copy-paste prompt for the next ChatGPT research chat

Continue my CIGAT-ESM2 / protein-binder architecture research from the private GitHub repository `deveshwarnaskar/esm2-gatv2-interface-research`.

Treat **GitHub as authoritative**, not chat memory. First read `docs/CHAT_HANDOFF_20261010_REFERENCE_KERNEL.md` on branch `research/v19-reference-conditioned-kernel-20261010`, then inspect current remote branch heads and recent commits because another model may have continued concurrently. At the time this handoff was written, that branch was at or after commit `484351fe2bbc3f419d45fc4378b3db1263cfffee`; do not assume it is still the newest head without checking.

## Tools/connectors to use

Use the **GitHub connector/plugin** for the private repository: branches, commits, files, PRs, status, and remote heads. Use **Remote Desktop Commander** for the authorized Windows/WSL machine, especially WSL `Ubuntu-26.04`, local worktrees, terminal execution, Python, tests, experiment scripts, git commits, and pushes. Use **web search** for current literature/code/prior-art audits; do not use web search as a substitute for private-repo state. Use the project/files connector for attached/project PDFs or documents when needed. The reusable ML Python is `/home/dev/esm2-gatv2-v12/.venv/bin/python`; plain system Python may not have torch. Keep experiments bounded and CPU-compatible unless a frozen protocol explicitly requires something else.

## Non-negotiable preservation rules

Do **not** overwrite or reopen PR #5 or PR #6. Preserve all negative results. Do not reopen the V8 confirmation simply to rescue a development failure. Keep the original validation/final holdout sealed unless a preregistered advancement rule explicitly justifies opening it. Do not retune a failed frozen endpoint after seeing the result and call it the same confirmation. Commit and push checkpoints frequently so work survives chat failure. Do not claim novelty or wet-lab efficacy without evidence.

## What is already exhausted / should not be restarted

Do not restart V12-V18 registration-residual variants. V19-SR and V19-SR2 failed on the earlier sign-reversal endpoint. KRAS structural endpoint failed prospectively. JUN structural-context endpoint showed real positive descriptive signal but formally failed frozen coverage. Cross-predictor disagreement failed. Sequential experimental-survival passed on CD20 but failed independent EGFR confirmation. The Hodge-projected/integrable transition successor failed; do not tune it on the same endpoint. The stationary-distribution detour was rejected algebraically because `log pi_m - log pi_w` collapses back to an integrable state potential and cannot retain the raw directed-transition advantage.

## Current architecture line and models

The strongest current candidate is the **V19 reference-conditioned normalized transition kernel**:

`K_i(a | w,B,T) = softmax_a[ log P0_i(a|B) + q_i(w -> a | B,T) ]`

where:
- `P0_i(a|B)` is a frozen structure-compatible amino-acid prior; the intended full integrated architecture uses **official ProteinMPNN** as this prior.
- `q_i(w -> a | B,T)` is a learned target-aware ordered transition/refinement field conditioned on the current/reference residue `w`, binder/local context `(B,i)`, and target `T`.
- `K` itself is the normalized 20-amino-acid design/refinement distribution used for generation/refinement.
- experimental mutation supervision uses the same kernel through `D_K(w->m,T)=log K_i(m|w,B,T)-log K_i(w|w,B,T)`.
- no auxiliary target classifier, detached reward model, or separate mutation-effect escape head is allowed.

Mechanism-development representations currently use **frozen ESM-2 8M layer-6 embeddings**. Official ProteinMPNN is intended as the frozen structural prior in the full architecture. **RFdiffusion** remains optional upstream backbone generation only and is not the claimed novelty. Generic ESM2+GATv2, RFdiffusion+ProteinMPNN, target-aware inverse folding, mutation scoring, affinity guidance, multistate design, and generic quality correction are prior art and must not be claimed as novelty.

Relevant implementation files on the candidate branch include:
- `src/interface_esm/reference_transition_kernel.py`
- `tests/test_reference_transition_kernel.py`
- `scripts/experiments/run_v19_reference_transition_kernel_gate.py`
- `scripts/experiments/run_v19_reference_kernel_jun_confirmation.py`

Focused kernel unit tests pass 5/5.

## Evidence that led here

### Direct V19 state-potential model C on bZIP54
4,717 complete canonical single-AA mutation panels x 54 partners; six whole-bait held-out folds.
- scalar ordered-transition control B Spearman: `0.20391127667519063`
- direct normalized V19 state-potential C: `0.18216243323007505`
- C missed the frozen within-0.02-to-B rule by only `0.0017488434451155976`.

### Hodge/raw pairwise transition evidence
A learned raw 20x20 target-conditioned transition field reached bait-macro Spearman about `0.215340`, above scalar B `0.203911`, but projecting it into a single integrable state potential dropped performance to about `0.163661`. This is important: useful target-specific signal exists in the **non-integrable ordered transition field**, and forcing it into one absolute 20-AA state potential discards information.

### Reference-conditioned K on bZIP54 — PASS
Result: `docs/V19_REFERENCE_CONDITIONED_TRANSITION_KERNEL_RESULT_20261010.md`
Raw JSON: `results/v19_reference_transition_kernel_20261010/result.json`
- B: `0.20391127667519063`
- C: `0.18216243323007505`
- K: `0.21296028905423828`
- K-C: `+0.030797855824163226`
- K-C 20k bootstrap 95% CI: `[+0.006204218008247878,+0.05558141021825078]`
- K beat C in `67.65%` of held-out baits.
- centered-profile RMSE: B `0.8038596`, C `0.8006713`, K `0.7907024`.
- all five frozen advancement checks passed.
- K head had 7,840 trainable parameters in this gate.

### JUN independent-source confirmation — FORMAL FAIL, but K > C
Result: `docs/V19_REFERENCE_KERNEL_JUN_CONFIRMATION_RESULT_20261010.md`
Raw JSON: `results/v19_reference_kernel_jun_confirmation_20261010/result.json`
- 294 complete canonical JUN substitutions x 52 physical partner contexts; six held-out target folds.
- B: `0.6023580066947413`
- C: `0.5475704567541303`
- K: `0.5810212180110139`
- K-C: `+0.033450761256883704`; bootstrap 95% CI `[+0.021246220710506428,+0.04596304394773782]`.
- formal failure because K-B=`-0.021336788683727462` exceeded the frozen within-0.01 tolerance and K beat C in only 3/6 folds rather than >=4/6.
- Preserve this failure. Do **not** retune JUN.

Important identifiability issue: for observed off-diagonal substitutions, scalar B and kernel K use essentially the same ordered `(w,m)` functional class, while K additionally interprets the learned field as a normalized 20-AA row distribution. Their independent initialization/optimization can therefore create B-vs-K differences that do not cleanly measure representational capacity. A stronger next experiment should test the **actual candidate-amino-acid distribution/refinement behavior** or use a **weight-tied conversion** from the same learned ordered transition field.

## Exact next work — do this, do not wander

1. Inspect remote heads and preserve any concurrent work.
2. Freeze a **new distribution-level/weight-tied confirmation** that directly tests whether the full 20-AA kernel ranks/refines candidate amino acids correctly, instead of comparing independently initialized B and K copies on only observed off-diagonal substitutions.
3. Prefer a genuinely independent dataset/target family if a public one with candidate-AA distributions or dense substitution panels can be pinned. If no clean source exists, document that limitation rather than fabricating a confirmation.
4. Run an exact full-text/code prior-art audit for the narrow conjunction: **frozen inverse-folding prior + target-conditioned ordered mutation field + current/reference-residue conditioning + normalized 20-AA refinement kernel used directly for generation + experimental cross-target mutation supervision through the same kernel**.
5. Broad prior art does not kill the candidate by itself; look for the exact mechanism or an effectively equivalent implementation. Search papers, supplementary methods, public code, arXiv/bioRxiv/medRxiv, GitHub, and model documentation. Build a collision table with exact equations and differences.
6. If the candidate survives both a stronger distribution-level independent confirmation and exact-mechanism audit, freeze it as the manuscript architecture candidate and integrate the head with **official ProteinMPNN**. RFdiffusion can remain upstream backbone generation; it is not the novelty.
7. Only after preregistered advancement should protected project holdouts be considered. Do not open them to rescue development failures.

## Scientific standard

Be conservative. A bZIP54 development pass plus K>C on JUN is **promising research evidence**, not proof of a novel publishable architecture. Do not call the architecture globally novel until exact-mechanism prior-art survives. Do not claim improved real binder success, affinity, specificity, or therapeutic efficacy without prospective evidence. Predicted structures are not experimental structures. One protein family is not broad generalization.

The project goal is not to keep inventing V20/V21 variants. The goal is to make one narrow mechanism survive: algebraic sanity, frozen controls, independent evidence, exact prior-art audit, and then integrated inverse-folding design. If the reference-conditioned kernel fails a properly independent distribution-level test, preserve the failure and decide whether to reframe the contribution around the benchmark/negative-results/mechanistic finding rather than endlessly tuning.
