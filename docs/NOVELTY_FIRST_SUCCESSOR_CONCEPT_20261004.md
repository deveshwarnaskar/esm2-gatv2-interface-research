# Novelty-First Successor Concept — 2026-10-04

## Status

This document is a **research concept checkpoint, not a novelty claim**.

- PR #5 and PR #6 remain the preserved negative/diagnostic record.
- The current CIGAT family is retained as a baseline and falsification history, not as the final novel architecture.
- The original reserved final holdout must remain untouched until a final candidate is frozen.
- This concept must survive an exact-mechanism prior-art audit before implementation is treated as the new research contribution.

## What old CIGAT actually did

Old CIGAT received:

1. target amino-acid sequence;
2. target 3-D backbone coordinates;
3. binder/partner 3-D backbone coordinates;
4. binder sequence with selected residues masked.

The serious PINDER experiments used native protein-protein complexes from PINDER/PDB-style structural data. They were **not RFdiffusion-generated binders**.

A frozen ESM-2 encoded sequence context. A target-to-binder structural graph supplied interface geometry to a GATv2 adapter. The adapter produced a structural message that was injected into binder hidden states through a learned residual gate. The native ESM-2 token head predicted amino-acid probabilities for masked binder positions.

So the practical task was:

`target sequence + target structure + binder backbone + partial binder sequence -> amino-acid probabilities at design/masked binder positions`

Old CIGAT did not predict the fold, did not generate the binder backbone, and was not an ESMFold-style structure predictor.

## What is already solved by prior work

The project must not claim novelty for any of the following broad ideas:

- ESM-2 plus supplied 3-D structure;
- a residue graph or GNN attached to a protein language model;
- structure-conditioned masked-residue prediction;
- backbone-to-sequence inverse folding;
- complex backbone to designed chain sequence;
- docking/decoy discrimination;
- confidence/gating in general.

Important reference points include:

- **ProteinMPNN**: strong backbone-conditioned sequence design, including fixed/designable chains in complexes.
- **LM-Design**: protein language model plus structural encoder/adapter for inverse folding, including complexes.
- **PST**: frozen ESM-2 with structural graph extraction and masked-token structure-aware learning.
- Other structural PLM, interface-design, docking and confidence methods must be included in the exact-mechanism audit.

Therefore “ESM-2 + GATv2 + interface geometry” is not a defensible novelty claim by itself.

## Current external-baseline result

On the 64-complex independent post-release comparison, lower NLL is better:

- frozen ESM-2: **2.701985**
- official PST 8M checkpoint: **2.700833**
- CIGAT successor pose-wide arm: **2.699091**

The pose-wide point estimate is numerically lower than PST by about **0.001742 NLL**, but the relevant confidence intervals are wide and no robust superiority over PST is established. The PST checkpoint is also an externally pretrained descriptive baseline rather than an equal-budget retraining comparison.

On the stricter 59-complex sensitivity:

- frozen ESM-2: **2.669586**
- pose-wide: **2.663388**
- PST: **2.682186**

Again, this does **not** establish that CIGAT is better than PST or that the mechanism is novel. The study is small, residual remote homology may remain, and there is no direct statistically convincing CIGAT-vs-PST superiority claim.

## Candidate successor task

The successor should stay focused on **target-conditioned binder sequence design**, not on building another fold predictor or another generic docking scorer.

### Inputs

For one target/binder design problem:

**Target**
- amino-acid sequence;
- 3-D structure/backbone coordinates.

**Candidate binder**
- 3-D binder backbone;
- optional fixed binder residues;
- a design mask indicating which binder positions may be designed.

During development, the binder backbone can come from native/curated complex datasets such as PINDER. In a later de-novo pipeline, the candidate binder backbone could come from RFdiffusion or another backbone generator. RFdiffusion is not part of the core successor mechanism.

### Primary output

For every designable binder residue, output a probability distribution over the 20 amino acids.

Example:

`target + target structure + candidate binder backbone -> P(amino acid at each design position) -> candidate binder sequence`

The practical product remains a **target-aware binder sequence designer**.

### Additional interpretable output

The model should, if justified by the prior-art gap, estimate the **incremental target-interface contribution** at each design position: how much information the target/interface adds beyond the binder backbone and sequence context alone.

This must not be confused with a generic docking score.

## Candidate architectural principle

The exact architecture is deliberately **not frozen yet**. The following is a hypothesis to audit, not a finished claim.

### 1. Strong binder-only design foundation

Use or reproduce a strong established inverse-folding baseline rather than rebuilding a weaker one just to make the repository look novel.

This branch answers:

`What amino acid makes sense for this binder backbone even if the target is ignored?`

### 2. Target/interface reasoning channel

Encode the target sequence and supplied target-binder geometry. Rich relative geometry may include distances, local-frame orientation and interface contacts. GATv2 may be retained as one interaction operator if evidence supports it, but GATv2 itself is not the novelty claim.

This branch answers:

`What extra information does the specific target interface provide for this binder residue?`

### 3. Explicit baseline-vs-target-conditioned predictions

Maintain a binder-only prediction and a target-conditioned prediction.

Conceptually:

- `P0(a_i) = P(a_i | binder backbone/context)`
- `P1(a_i) = P(a_i | binder backbone/context, target, interface geometry)`

The research target is the **incremental contribution of the target interface**, not merely whether the model can consume structure.

### 4. Interface-contribution / utility mechanism

If the exact idea survives prior-art review, learn a residue- and pose-dependent quantity describing whether target-interface information should materially influence the amino-acid prediction.

The key distinction from old CIGAT's global gate is that the contribution can vary by target, binder, pose and residue.

### 5. Counterfactual pose pairs as a training/control tool

For some experiments, keep target sequence, binder sequence/backbone and design positions fixed while changing only the target-binder relative pose using physically plausible alternatives.

These pairs are intended to test whether the target-conditioned branch is truly using interface geometry. The project should **not** become a generic “good docking pose vs bad docking pose” classifier.

## What the successor is NOT

It is not:

- ESMFold 2;
- AlphaFold replacement;
- RFdiffusion replacement;
- a generic docking scorer;
- “GATv2 for proteins” as a novelty claim;
- “ESM-2 + structure” as a novelty claim;
- a cosmetic rearrangement of already published modules.

## Required research gates before heavy implementation

### Gate 0 — Closest-system reproduction and literature map

Reproduce/use the strongest relevant baselines under matched inputs where feasible, including ProteinMPNN, PST and the closest available target-conditioned/structure-aware design methods. Audit LM-Design and other directly relevant systems even when exact retraining is impractical.

### Gate 1 — Exact unsolved capability

Write one precise sentence describing a capability that the closest methods do not already provide.

If no such capability survives scrutiny, refine the research question before coding a successor.

### Gate 2 — Exact-mechanism collision audit

Search specifically for the proposed mechanism, not just the task. Include interface-conditioned inverse folding, residue-level target contribution, adaptive structure reliability, confidence-guided design, native/decoy training, contrastive structure-sequence learning, docking-aware design and related work.

If an equivalent mechanism already exists, reject the proposal early.

### Gate 3 — Implement only the surviving mechanism

Reuse established components wherever possible. The novel code should correspond directly to the surviving research gap.

### Gate 4 — Matched evidence

Compare against strong baselines on the same examples, masks/design positions and metrics. Preserve development/selection discipline and family/domain separation.

### Gate 5 — Independent confirmation

A positive result must reproduce on a prospectively defined independent family/domain cohort. The original final holdout stays untouched until the final candidate and protocol are frozen.

## Scientific claim policy

Until all gates are satisfied, use language such as:

- “candidate successor”;
- “novelty under audit”;
- “no novelty claim established.”

Do not describe the successor as unique, first-ever, state of the art, or publication-ready before the exact mechanism and evidence support those statements.

## Long-term pipeline if the successor succeeds

`target sequence + target structure`
`-> backbone generator such as RFdiffusion (optional future stage)`
`-> candidate binder backbone`
`-> successor target-aware sequence designer`
`-> candidate binder sequence`
`-> independent structural/complex evaluation`

The research contribution, if one is eventually established, should live in the **target-aware sequence-design mechanism**, not in the external backbone generator or evaluator.
