# Chat handoff — V19 reference-conditioned transition kernel — 2026-10-10

**Repository:** deveshwarnaskar/esm2-gatv2-interface-research
**Active branch:** research/v19-reference-conditioned-kernel-20261010

Treat GitHub as authoritative. Preserve PR #5, PR #6, all negative results, V8 confirmation, and the original validation/final holdout. Inspect branch heads before editing because concurrent work may exist.

## Current primary architecture candidate

K_i(a | w,B,T) = softmax_a[ log P0_i(a|B) + q_i(w -> a | B,T) ]

- P0: frozen structure-compatible prior; eventual full architecture uses official ProteinMPNN.
- q: target-aware ordered transition/refinement field conditioned on current/reference residue w, local binder context B,i, and target T.
- K is the normalized 20-AA design/refinement distribution itself.
- Mutation supervision uses D_K(w->m,T)=log K(m|w,B,T)-log K(w|w,B,T).
- No auxiliary target classifier or detached reward head.

## Models and representations

- ESM-2 8M, frozen, layer 6 embeddings for mechanism-development context features.
- Official ProteinMPNN is the intended frozen structural prior in the integrated architecture.
- RFdiffusion remains optional upstream backbone generation only; it is not the claimed mechanism.
- Generic ESM2+GATv2, RFdiffusion+ProteinMPNN, target-aware inverse folding, mutation scoring, and affinity guidance are prior art and not novelty claims.
- K trainable head in the bZIP54 gate had 7,840 parameters.

## Latest results

### Direct V19 C near-miss on bZIP54
- 4,717 complete single-AA mutation panels x 54 partners; six whole-bait held-out folds.
- B scalar ordered-transition Spearman: 0.20391127667519063.
- C direct normalized state-potential Spearman: 0.18216243323007505.
- C missed the frozen within-0.02-to-B rule by only 0.0017488434451155976.

### Hodge-projected transition experiment
- Raw 20x20 transition field reached Spearman 0.215340, above scalar B 0.203911.
- Hodge-projected integrable generator fell to 0.163661, showing useful non-integrable transition signal is lost when compressed to one absolute state potential.
- JUN Hodge gate also failed; do not revive by tuning the same endpoint.

### Reference-conditioned K on bZIP54 — PASS
- Result doc: docs/V19_REFERENCE_CONDITIONED_TRANSITION_KERNEL_RESULT_20261010.md
- Result JSON: results/v19_reference_transition_kernel_20261010/result.json
- B: 0.20391127667519063
- C: 0.18216243323007505
- K: 0.21296028905423828
- K-C: +0.030797855824163226
- K-C 20k bootstrap 95% CI: [+0.006204218008247878,+0.05558141021825078]
- K beat C in 67.65% of held-out baits.
- RMSE: B 0.8038596, C 0.8006713, K 0.7907024.
- All five frozen advancement checks passed.

### JUN independent-source K confirmation — formal FAIL, but K > C
- Result doc: docs/V19_REFERENCE_KERNEL_JUN_CONFIRMATION_RESULT_20261010.md
- Result JSON: results/v19_reference_kernel_jun_confirmation_20261010/result.json
- 294 complete JUN substitutions x 52 physical partner contexts; six held-out target folds.
- B: 0.6023580066947413
- C: 0.5475704567541303
- K: 0.5810212180110139
- K-C: +0.033450761256883704; bootstrap 95% CI [+0.021246220710506428,+0.04596304394773782].
- Formal fail because K-B=-0.021336788683727462 exceeded frozen within-0.01 tolerance and K beat C in only 3/6 folds.
- Preserve this failure. Do not retune JUN.
- Important identifiability issue: on observed off-diagonal substitutions B and K share the same ordered-pair functional class but were independently initialized; the next confirmation should test actual candidate-AA distribution/refinement behavior or use a weight-tied conversion.

## Stationary-transition detour
- Invariants passed, but the idea was algebraically rejected before biological fit because log pi_m-log pi_w collapses back to an integrable state potential and cannot retain the raw transition-field advantage.

## Focused code state
- src/interface_esm/reference_transition_kernel.py
- tests/test_reference_transition_kernel.py
- scripts/experiments/run_v19_reference_transition_kernel_gate.py
- scripts/experiments/run_v19_reference_kernel_jun_confirmation.py
- Focused unit tests currently pass 5/5.

## What remains, in order
1. Do not retune the failed JUN gate.
2. Freeze a new confirmation that evaluates the actual 20-AA candidate distribution/refinement behavior, ideally with weight-tied conversion to remove B-vs-K initialization confounding.
3. Run an exact full-text/code prior-art audit for the narrow conjunction: frozen inverse-folding prior + target-conditioned ordered mutation field + current/reference-residue conditioning + normalized 20-AA refinement kernel used directly for generation + experimental cross-target mutation supervision through the same kernel.
4. If K survives prior-art audit and a stronger independent distribution-level confirmation, freeze it as the manuscript architecture candidate and integrate with official ProteinMPNN.
5. Only after preregistered advancement should the protected project holdout be considered. Do not open it to rescue development failures.

## Novelty status
No proven novelty claim yet. K is the strongest architecture candidate so far. It passed the bZIP54 mechanism gate and independently beat original V19 C on JUN, but the frozen JUN replication rule still failed. Exact mechanism novelty and stronger cross-source distribution-level validation remain.

## Copy-paste prompt for the next chat
Continue the CIGAT-ESM2 / protein-binder research from GitHub. Treat the repository as authoritative. First read docs/CHAT_HANDOFF_20261010_REFERENCE_KERNEL.md on branch research/v19-reference-conditioned-kernel-20261010, then inspect current branch heads because another model may have continued concurrently. Preserve PR #5, PR #6, all negative results, V8 confirmation, and the original final holdout. Do not restart V12-V19 history. The current primary candidate is the V19 reference-conditioned normalized transition kernel K. bZIP54 passed; the frozen JUN independent-source confirmation formally failed although K significantly beat original V19 C. Continue from the ordered next steps in the handoff: freeze a distribution-level/weight-tied confirmation, perform an exact-mechanism novelty audit, and do not retune failed gates post hoc. Commit and push every checkpoint.
