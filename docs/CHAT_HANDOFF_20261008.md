# Chat handoff checkpoint — 2026-10-08

Purpose: make the repository authoritative when the current ChatGPT conversation reaches its length limit. New chats should read this file first, then inspect current branch heads and committed evidence before continuing.

## User intent

The user wants the fastest scientifically defensible route to a genuinely novel protein-binder sequence-design architecture, with rigorous prior-art checking, leakage control, family-separated evaluation, preservation of negative results, frequent commits/pushes, and no novelty claim unless exact-mechanism collision and data gates pass.

## Protected history

- PR #5 is the completed negative Gate C checkpoint. Preserve it; do not rewrite or restart it.
- PR #6 is preserved exploratory successor work. Do not overwrite or merge it as part of the new architecture search.
- Original exposed validation and final holdout remain sealed from new model selection.
- V5 independent binder family screen reached nine clean family components, but the frozen LightDock competing-pose protocol failed: 0/270 eligible poses across 0/9 families. Do not relax thresholds or reopen the same pose route post hoc.

## What CIGAT-ESM2 actually was

The original CIGAT-ESM2 model inserted an asymmetric target-to-binder GATv2 update inside frozen ESM-2 so correct interface geometry could alter ESM-2 amino-acid logits. Its original candidate contribution was same-sequence counterfactual interface-geometry utility, not the broad ESM-2 + GATv2 combination. Its main supervision/evaluation was native-residue recovery and geometry utility, not direct experimental binding optimization.

Important correction: CIGAT was already target-aware and already changed ESM-2 amino-acid logits. Therefore "target-conditioned 20-AA prediction" is not a valid new novelty claim, even relative to this repository's own earlier architecture.

## Current novelty status

NO novel architecture has been finalized yet.

The broad combination RFdiffusion + ProteinMPNN + ESM-2 + GATv2 is not novel. Twenty-canonical-amino-acid output is standard and not novel. Target conditioning, per-residue 20-AA distributions, affinity supervision, multistate design, target-specific residue utility, quality correction, and base-model + residual/gating mechanisms each have prior-art collisions.

The leading *conditional* hypothesis is narrower:

1. keep a fixed binder backbone for the core experiment;
2. use a binder-only structural prior (official ProteinMPNN P0) for fold-compatible 20-AA preferences;
3. use a target/interface structural model (GATv2 is one possible implementation, but not itself the novelty) to emit a target-dependent per-amino-acid correction u_i(a;T,G);
4. optionally use ESM-2 8M as sequence-context feature/control/ablation rather than claiming ESM-2 as the novelty;
5. separately model or control target-independent mutation/protein quality where measured;
6. supervise/evaluate the target-dependent component using repeated measured mutation x target-context data, so the same mutation can be compared across target conditions;
7. test on genuinely unseen binder and target families.

Conceptually:

P(a_i | B,T,G) = softmax(log P0_i(a|B) + u_i(a;T,G))

The intended interaction-specific signal is approximately a target differential:

q_i(a,t) = [y(s_i=a,t)-y(s_i=wt,t)] - [y(s_i=a,t_ref)-y(s_i=wt,t_ref)]

This asks whether an amino-acid substitution becomes specifically better or worse because the target changed, rather than merely being a generally good mutation. The double-difference itself is standard and is not a novelty claim.

Current formal status: CONDITIONAL CANDIDATE / NOVELTY UNPROVEN.

## Why this differs from old CIGAT

Old CIGAT asked whether correct interface geometry helps ESM-2 recover the native amino acid better than wrong geometry. The current candidate asks whether the model's target-dependent 20-AA preference shift corresponds to experimentally measured target-specific mutation effects after controlling general mutation/protein-quality effects. Native residue recovery is not equivalent to measured interaction utility.

## RFdiffusion role

RFdiffusion is deliberately outside the first architecture-identification experiment. First hold the binder backbone fixed so any gain can be attributed to sequence/interaction modeling rather than a better generated backbone or pose. If the fixed-backbone mechanism survives novelty and data gates, RFdiffusion can later supply de novo candidate backbones and eventually support a backbone-sequence co-design extension. RFdiffusion + ProteinMPNN as a pipeline is established prior art and cannot be the novelty claim.

## Relevant branches and latest known state

Before writing anything, fetch current heads because another model may work concurrently.

- `research/assay-interaction-v6-20261007`: last verified head in this chat before this handoff was `37bbaf3d71bf7a8df6344a542df0f07d17137c2e` before adding this file. It contains the V6 measured-assay/fallback work and AbDist evaluation code.
- `research/counterfactual-interface-contribution-20261004`: last verified head was `08cd89effadbde5991ddcffc679b122821eb8ffb`, preserving blinded AB-Bind paired-target measured differential analysis.
- `research/post-v5-architecture-gap-20261007`: contains the exact capability audit and the conditional interaction-specific architecture narrowing.
- `research/independent-binder-baselines-20261006`: preserves V5 family/pose negative evidence.

Never force-push over concurrent work. Fetch first, compare branch heads, and preserve other-model commits.

## V6 / data state to preserve

- V6 paired measured-data family gate failed under the frozen protected-family screen. Do not change family criteria after viewing outcomes.
- AbDesign fallback has 658 single-mutant rows across 14 PDB panels / 13 exact antigen-sequence clusters, but all are protected-family tainted and therefore descriptive rather than independent confirmation.
- ProteinMPNN fallback results already exist and did not show a consistent antigen-context gain on the frozen primary metric.
- AbDist sequence-only assay-trained baseline was frozen before evaluation. Commits before this handoff included:
  - `d61e8b8` freeze protocol;
  - `fa8c611` evaluation implementation;
  - `37bbaf3` dependency-removal/deterministic implementation patch.
- The AbDist run had not yet been captured as a completed committed result in this chat. Do not invent results. Optimize runtime only if semantics remain exactly frozen, then run, rerun deterministically, document and commit results.
- AB-Bind has 51 exact same-antibody mutations measured across two target contexts in only three systems (34 bH1 VEGF/HER2, 9 CR1 BoNT/A1/A2, 8 E2 MT-SP1/Epithin). Useful diagnostic only; insufficient for family-generalized training.
- Anthropic V3 is a no-go for clean small-mutation per-residue supervision under the frozen audit.
- AbAgym has many rows but very few antibody-mutated independent systems; do not count rows as families.
- SEPIA remains a potentially valuable source only if raw pairwise measurements, mutant identities, pseudo-structures/family mapping and usable terms can actually be verified. Do not assume row count equals independent systems.
- AbDesign 2.0 / Pembrolizumab-PD1 is a possible quality-aware single-family diagnostic source if public data can be pinned. It cannot repair independent-family generalization because it is one family and overlaps protected anchors.

## Important prior-art collisions already identified

Do not claim novelty from any of these broad ideas alone:

- ESM-2 + GATv2
- target-conditioned inverse folding
- ProteinMPNN/base prior + target correction/residual
- learned gate/reliability correction
- contact-gated target features
- positive/negative or multistate logits
- affinity-guided sequence optimization
- DPO/property guidance
- target-specific residue scanning
- quality-vs-interaction decomposition
- same-sequence pose scoring
- generic ensemble conditioning
- multistate on/off-target design

Closest named collisions already reviewed include ProteinMPNN, LigandMPNN, Hsu antigen-aware inverse folding, SimBinder-IF, Refold, AgForce, ConTact, RedNet, Odin-Multi, ADAPT 2017, AlphaBind, ProteinGuide, Proteina-Complexa, ALLM-Ab, AbRank/WALLE-Affinity, Caliby, ESpma and de Kanter quality/interaction work.

No exact published system has yet been *verified by this project* to jointly satisfy all of the current narrow requirements, but absence has NOT been established. Novelty claim remains NONE until the exact audit and experiments justify otherwise.

## Immediate next actions in a new chat

1. Read this file plus `docs/INTERACTION_IDENTIFIABLE_SUCCESSOR_DECISION_20261007.md`, `docs/POST_V5_EXACT_CAPABILITY_AUDIT_20261007.md`, `docs/LONG_RUNNING_ENGINE_ASSIGNMENT_V6_20261007.md`, `docs/DATA_ENGINE_TO_ARCHITECTURE_HANDOFF_20261007.md`, and current V6 result/freeze docs.
2. Fetch branch heads and inspect concurrent commits before writing.
3. Finish the AbDist fallback result without changing its frozen protocol; commit exact result and caveats.
4. Continue exact prior-art collision audit focused on the *joint* mechanism, not component names.
5. Verify usable measured paired/factorial data and independent families. Count families, not mutation rows.
6. Only if both data and collision gates survive, freeze the smallest target-differential, quality-disentangled 20-AA architecture and matched ablations before training.
7. Keep RFdiffusion as a later backbone-generation extension until the fixed-backbone sequence mechanism is identifiable.
8. Preserve all negative results and original final holdout.

## User communication preference

The user wants action rather than repeated planning, frequent durable checkpoints, and direct progress reports. Do not pause after a failed gate: preserve the failure, then continue to the next predeclared path. Do not exaggerate progress or call a candidate novel before evidence supports it.
