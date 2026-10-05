# Independent post-release comparison: full negative evidence

The pinned [Actions run 36844634300](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/36844634300) scored **64 distinct selected complexes, 201 fixed masked binder-interface residues**, using the frozen ESM-2 8M and all six archived three-seed development arms plus an acute graph-source ablation. The exact input digest, raw per-residue probabilities, 64-family table and paired confidence intervals are in `results/post_release_independent_20261001/`. The original 58-example validation and 58-example final holdout were not evaluated.

The registered 64-family frozen ESM-2 family-macro NLL is **2.701985**. The three-seed intra-wide value is **2.712295** (delta +0.010310, 95% family-bootstrap interval [−0.010480, +0.030510]); the trained source-cycle control is **2.712918**. Their direct native-minus-control delta is **−0.000623** [−0.006660, +0.005296]. The small intra arm is worse at 2.719259; the target-sequence-wide arm is 2.715943; the joint arm is 2.712686. The pose-wide arm is **2.699091**, nominally 0.002893 lower than frozen ESM-2, with interval [−0.022663, +0.016703]. It beats sequence-wide by 0.016851 NLL in point estimate, with interval [−0.035893, +0.003779]. These intervals do not establish a reproducible gain. The acute source reassignment worsens an intra-wide model by 0.005408 [0.000917, 0.010541] in the opposite subtraction; this out-of-distribution perturbation does not establish that training exploited native geometry, because the trained source-cycle comparator ties native at matched capacity.

A score-blind shorter-domain alignment audit then found five credible historical overlaps missed by the registered bilateral coverage rule. The predeclared 59-family sensitivity removes 10VB, 8SE7, 8VSR, 9H1N and 9W3A and retains **188 masked residues**. Frozen ESM-2 is 2.669586; intra-wide 2.674528 (delta +0.004942 [−0.016890, +0.025873]), trained source-cycle 2.675209, and pose-wide 2.663388 (delta −0.006198 [−0.025851, +0.013173]). Native-minus-trained-source-cycle remains −0.000681 [−0.006900, +0.005212]. The qualitative interpretation is unchanged. This sensitivity is an exploratory filter fixed by sequence before reading model outcomes, not a second registered test. Its remaining 30–40% short-domain matches and possible remote structural homologs prevent a claim of complete evolutionary independence.

This is **masked native-sequence reconstruction**, not binding or pose discrimination. No credible physically matched wrong-pose decoy has been evaluated, and the earlier V1–V4 feasibility failures remain negative evidence. The native-pose point estimate is a reason to investigate pose-conditioned learning with a valid decoy and larger family-diverse training data, not evidence for binding benefit. None of the current comparisons shows that ESM-2 model size or runtime is the bottleneck; subsequent mechanism work remains on 8M. The fresh exact-mechanism audit identifies PST and LM-Design as close structural adapter prior art, so no architectural novelty is claimed.

Next decisions: retain all old and new failed arms; construct a stricter domain-aware, family-separated future cohort before further confirmation; assess physical docking-pose controls with clash and interface matching; and benchmark any new pose-conditioned design against frozen ESM-2, trained source-cycle, sequence-wide, pose-wide and an established structural inverse-folding method under the same masks. Architecture training/tuning must use development data, never this cohort or the untouched original final holdout.

## Physical-pose feasibility follow-up

The new deterministic V5 rigid-body rule matched **0/64** at the Cα level
when every native receiving-interface residue had to be preserved. V6
retained the same scored residues and constrained total receiver count and
edge/distance profiles, matching **32/64** at the Cα level. The [source-hash
and all-heavy-atom audit](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/36846226098)
qualified **0/32**: 67 individual candidates clashed and the sole clash-free
candidate lost half of its native heavy-atom contact density. The complete
failure ledger is in `results/rigid_pose_v5_v6_20261001/`. No physical
native-versus-wrong-pose score is available. Further pose testing requires
independently generated docking/relaxed alternatives, not a threshold change
to make this failed control pass.

## Established 8M structural baseline

The [official PST `pst_t6_so` external baseline](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/36846963531) was scored with exactly the same masks and a native intrachain 8 Å graph. It gives NLL **2.700833** versus ESM-2 **2.701985** across 64 families (paired delta −0.001152 [−0.109943, +0.106868]), and **2.682186** versus **2.669586** on the 59-family homology sensitivity (delta +0.012600 [−0.095234, +0.123678]). This established model has vastly more structural pretraining and a different architecture, so it is a descriptive baseline, not an equal-budget arm. Even here the small diverse sample does not establish a stable structural masked-reconstruction gain. Raw scores, checkpoint hash and the full caveats are in `results/post_release_independent_20261001/PST_EXTERNAL_FINDINGS.md`.
