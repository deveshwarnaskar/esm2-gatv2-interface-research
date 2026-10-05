# Attached novelty report: rapid decision audit

5 October 2026. This reviews the user-supplied 28-page *Novelty Audit and Research Plan for a Target-Conditioned Protein Sequence Designer Beyond CIGAT* against the committed PR #5/#6 evidence and the V0 successor branch. It is a research decision record, not a new model result.

## Facts already established

- The report correctly rejects ESM-2 plus structure, a gate, complex inverse folding, and pose classification as standalone novelty. It explicitly aims for a week-one **go/no-go**, not a publishable finding.
- PR #6's 64-complex descriptive NLLs are ESM-2 2.701985, PST 2.700833, and pose-wide successor 2.699091. No robust CIGAT-versus-PST superiority is established.
- The separate 26-family-component Dockground cohort is frozen at 20 training components and 6 development components (27 complexes total). It is a generic protein-interface feasibility cohort, not experimentally validated binder-design data or an independent decoy source.
- The matched full-backbone ProteinMPNN eight-complex pilot gave mean native-minus-wrong-pose native-sequence log-likelihood `-0.257271`, 2/8 positive, bootstrap CI `[-0.488014,-0.033998]`. This negative pilot is small, and it neither proves that ProteinMPNN cannot use pose nor validates the proposed successor.
- The original validation and final holdout are unavailable for new architecture selection; do not use them.

## Correction to the attached report's central objective

The report defines, at a fixed binder residue and fixed native amino acid, `U_i(G)=log P_G(y_i)-log P0(y_i)` and seeks `U_i(G+) > U_i(G-)` for matched native and wrong poses. Since the binder-only baseline is identical under the pair,

`U_i(G+) - U_i(G-) = log P_G+(y_i) - log P_G-(y_i)`.

Therefore the proposed hinge or pairwise ranking objective **does not learn an incremental contribution relative to P0 as a distinct signal**. It trains per-residue pose-conditioned sequence likelihood ranking. The explicit P0 branch is still useful for base sequence quality, absolute improvements, no-interface invariance, and interpretation, but claiming that its subtraction makes this particular ranking loss novel would be a mathematical error. To test an incremental design claim, the frozen protocol would need absolute comparisons to P0, such as positive-pose improvement and a bound on wrong-pose intervention, plus prospective AA-distribution and generated-sequence tests. Those additions themselves require a fresh collision audit; they are not automatically novel.

## Closest exact-mechanism check completed today

| Method/source | Relevant established capability | Boundary of current inspection |
|---|---|---|
| [RedNet paper](https://www.biorxiv.org/content/10.64898/2026.05.09.722041v1), [released code](https://github.com/zw2x/rednet_public) | Target side-chain-aware interface sequence redesign and contrastive on/off-target token decoding. Its `sampling_utils.py` computes `(1+alpha) logits_on - alpha logits_contrast`; `infer_pipeline.py` builds on/off-target batches. `loss_utils.py` implements masked residue cross entropy; the released `rednet_model.py` only supports the pretrain stage for training. | Released inference implements alternate **target** contexts, rather than proving training on a controlled wrong pose of the **same target**. Its weights/benchmark demand a CUDA environment and task mapping. This is a serious baseline and collision with broad claims, not a proof of exact same-pose-pair equivalence. |
| [LOGICA](https://arxiv.org/abs/2606.18703) | Context-conditioned token likelihood and logit-space contrastive learning with gated adapters, including biological partner contexts. | Public abstract does not establish matched physically plausible same-target pose interventions or binder-backbone-conditioned output. Need full method before a narrower novelty statement. |
| [ProteinMPNN](https://pmc.ncbi.nlm.nih.gov/articles/PMC9997061/) | Strong backbone-conditioned complex sequence design and explicit weighted multi-state logits. | Run the exact matched controls on identical examples/positions; a weak eight-example pose pilot is only a feasibility signal. |
| [AntiFold](https://arxiv.org/abs/2405.03370) | Antibody inverse folding with antigen information and residue-level binding-disruptive mutation probabilities. | Demonstrates that target-aware inverse folding and local AA effects are established; its abstract does not establish controlled same-target pose interventions. |
| [SimBinder-IF](https://arxiv.org/abs/2512.17815) | Frozen inverse-folding structure encoder with preference-trained decoder for stronger binding variants. | Preference supervision and binder design are established; different training labels and model class from proposed matched geometry intervention. |
| [GuideFlip](https://www.biorxiv.org/content/10.64898/2026.09.27.754145v1) | Prospective state-specific binder design against alternative receptor conformations. | Makes broad pose/state-specific design novelty especially unsafe; evidence does not by itself establish the proposed fixed-target-sequence rigid-pose residue likelihood objective. |
| [Refold](https://arxiv.org/abs/2603.14350) | Frozen inverse-folding logits with per-residue structural correction and utility gate. | Generic residual/gate is not a candidate claim. |

The existing [second V0 collision audit](SECOND_COLLISION_AUDIT_V0_20261005.md) rejects broad architectural novelty. The present source/code inspection reinforces that rejection. A literal full-input implementation collision is **not established**, but absence of one is also **not established**. Do not turn the narrow wording into a novelty claim.

## Accelerated three-day gate (starting 5 October)

1. **Day 1:** finish RedNet/LOGICA full-method and any relevant same-target decoy objective audit; identify exactly one capability outcome and design-position metric beyond pose classification. Screen the 20/6 cohort for binder relevance, target/binder family leakage, and decoy realism. If these fail, stop V0 training and commit the negative result.
2. **Day 2:** run the smallest predeclared matched evaluation on the frozen development families, with binder-only ProteinMPNN, complex ProteinMPNN, identity-shuffled target and wrong-pose controls on identical residues. If a revised objective remains defensible, freeze it **before** training; include controls for absolute target-conditioned improvement versus P0 and generated AA distributions. Use the 20 training families only for fitting, not the six development families.
3. **Day 3:** complete three-seed bounded mechanism comparison and independent decoy-source/family confirmation **only if data and compute allow**; report family-clustered intervals and all negative controls. Otherwise deliver a no-go with the precise data/compute block and the strongest baseline result. Freeze no final model without independent confirmation.

This is a **72-hour decision target**, not a promise that an experimentally validated or publication-grade novel binder design method will emerge. No new CIGAT variants, ESM-2 scale-up, or original final-holdout selection. Preserve PR #5/#6 and commit every completed gate.

## Current compute check

The linked Remote Desktop Commander device `DESKTOP-E173TN2` was online on 5 October. A read-only `nvidia-smi` command was unavailable in its PowerShell path, so CUDA availability is **unverified**. Do not make it a training dependency until hardware and environment are positively identified. GitHub Actions remains the recoverable experiment route if a bounded protocol passes the audit.
