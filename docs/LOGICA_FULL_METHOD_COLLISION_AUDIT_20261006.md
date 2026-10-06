# LOGICA full-method collision check and V0 novelty verdict — 6 October 2026

Primary source: Shao et al., [Contextualizing Biological Language Models across Modalities via Logit-Space Contrastive Alignment](https://arxiv.org/pdf/2606.18703), 45-page full paper, Sections 2.1–2.5 and Appendix B.4/C (read 6 October 2026). Related primary code: [RedNet sampling and model](https://github.com/zw2x/rednet_public). This audit narrows claims; it does not use or score the original validation/final holdout.

## Exact mechanisms in LOGICA

| Item | Full-paper mechanism | Collision with proposed target-interface residual |
|---|---|---|
| Position-level conditional output | Section 2.1 Eq. 2 defines a site-averaged `log pi_theta(x_i | x_without_i, y)`, with selected sites `A`; the text explicitly allows binding-interface residues as `A`. | A residue-level 20-AA distribution and likelihood-based interface score are established concepts, not a new capability by themselves. |
| Contrastive context objective | Eq. 1 is an InfoNCE/Bradley–Terry ranking distribution. Section 2.5 holds one modality fixed and replaces the other with corrupted, mutated or mismatched alternatives. | Native-vs-negative contextual log-likelihood ranking and partner/context corruption already exist. A same-target physical wrong pose is a narrower *intervention type*, not new contrastive math. |
| Reference cancellation | Section 2.2 Proposition 1 and Appendix C prove that shared wild-type reference terms cancel for matched mutation sets, leaving mutant-token log-likelihood differences. | Our `U_i(G+) - U_i(G-)` similarly cancels `log P0(y_i)`. Calling that pairwise V0 loss an explicit *trained* incremental P0 effect is invalid. |
| Fusion / reliability | Section 2.4 Eq. 5 uses native-head-preserving bidirectional cross-attention and a gated residual initialized near zero. | Contextual adapter, residual and gate are established mechanisms. |
| Design output | Section 2.6 and Appendix B.4 use contextual logits to generate or refine sequences by Gibbs sampling over design positions. | An output of sequence probabilities/generation, rather than only a docking score, is insufficient to claim novelty. |

LOGICA's reported contexts are protein–small-molecule ligand, TCR–peptide, and drug-conditioned resistance. Its main experimental input is tokenized sequences/molecules and context, not a documented target 3-D structure plus candidate binder backbone with an explicitly matched **same-target, physically plausible, contact-retaining wrong rigid pose**. We did **not** find that exact task in the inspected full text. That is a possible task-level distinction, not proof of a new method. The 393/447 no-contact failure in the current Dockground V0 makes that distinction untested by the current cohort.

## Other direct collision

The released [RedNet `sampling_utils.py`](https://github.com/zw2x/rednet_public/blob/main/src/rednet/sampling_utils.py) computes on/off-target contrastive design logits `(1+alpha) logits_on - alpha logits_contrast` at residue positions. Its [`infer_pipeline.py`](https://github.com/zw2x/rednet_public/blob/main/cli/infer_pipeline.py) creates on- and off-target batches for selective binder redesign. Its [`loss_utils.py`](https://github.com/zw2x/rednet_public/blob/main/src/rednet/loss_utils.py) has masked residue-level cross entropy. This is a serious target-aware sequence-design baseline; the released code does not establish same-target wrong-pose **training** in the inspected paths. No claim of absence from unpublished code or literature is made.

## Verdict

**Reject broad V0 novelty.** Interface-site conditional token probabilities, anchored context contrasts, a gated structural/contextual correction, and sequence generation each collide with established methods. The frozen V0 pose-pair loss additionally fails to isolate binder-only incremental value, and the current pose controls mostly remove the interface from the fixed design residues. No successor training result is needed to reach these two mechanistic/data conclusions.

A defensible question might remain: whether a target-conditioned sequence designer can change its amino-acid probabilities appropriately across *contact-matched, physically plausible alternative poses of the same target* on unseen binder/target families, beyond a matched complex inverse-folding baseline. This is a **hypothesis**, not a novelty statement. It requires independent binder-relevant data, a physical contact-matched intervention, and comparison with official complex-aware baselines. If those are unavailable, report the data limitation and preserve all negative evidence. Do not replace the requirement with an easy global contact/noncontact classifier.

Next checkpoint depends on the isolated independent-data/baseline workstream. Only after a precise residual failure of serious baselines is demonstrated should a formal architecture and another exact-mechanism collision audit be frozen. No scale-up beyond ESM-2 8M is indicated by the current evidence.
