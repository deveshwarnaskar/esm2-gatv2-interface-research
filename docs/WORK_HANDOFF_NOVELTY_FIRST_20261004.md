# GPT Work Handoff — Novelty-First Successor Research

Continue the protein-design research from the latest head of draft PR #6 in `deveshwarnaskar/esm2-gatv2-interface-research`. Treat GitHub, PR #5, PR #6, committed results and workflow artifacts as authoritative. Preserve all negative evidence.

## Immediate rule

If a bounded GitHub Actions audit is already running, let it finish and archive the result. Do not launch another long sequence of CIGAT variants merely because the current pipeline exists.

The current CIGAT and factorized successors are **diagnostic baselines**, not the final novel architecture.

## Project goal

The practical goal is target-conditioned binder **sequence design**, not fold prediction and not generic docking classification.

Inputs for the eventual design system should be:
- target amino-acid sequence;
- target 3-D structure;
- candidate binder backbone;
- optional fixed binder residues and design mask.

Primary output:
- a 20-amino-acid probability distribution for each designable binder position, yielding candidate binder sequences.

A later de-novo pipeline may supply candidate binder backbones from RFdiffusion or another generator, but RFdiffusion is not the research contribution.

## First task: novelty before architecture

Before implementing a successor, perform a deep exact-mechanism prior-art audit and matched-baseline study.

At minimum cover and, where practical, reproduce/use:
- frozen ESM-2;
- ProteinMPNN or another established complex inverse-folding baseline;
- official PST;
- LM-Design;
- the closest structure-aware PLM/adaptor methods;
- target/interface-conditioned sequence-design methods;
- confidence/reliability-gated structural design methods;
- native/decoy or counterfactual geometry training;
- docking-aware design/scoring methods;
- contrastive sequence-structure/interface methods.

Do not treat “ESM-2 + structure,” “GATv2,” “a structural gate,” “complex inverse folding,” or “good-vs-bad pose discrimination” as novelty. Those broad ideas are already occupied.

Produce a concrete capability matrix: inputs, outputs, training objective, geometry representation, target conditioning, whether binder-only and target-conditioned effects are separated, whether pose alternatives are used, whether the method designs sequence or only scores structure, and whether the mechanism controls structural influence at residue level.

## Candidate gap to test, not assume

One candidate direction is to explicitly separate:

`P0(a_i) = P(a_i | binder backbone/context)`

from:

`P1(a_i) = P(a_i | binder backbone/context, target, interface geometry)`

and learn/measure the **incremental target-interface contribution** at each design position, potentially using that contribution to control how strongly target geometry changes the sequence distribution.

Counterfactual pose pairs may be used as a training/control tool by keeping target sequence, binder sequence/backbone and design positions fixed while changing only the physically plausible relative pose.

However, this is only a candidate. Search specifically for prior work implementing an equivalent residue-level target-interface utility / adaptive contribution mechanism. If an equivalent method exists, reject this design before heavy implementation and identify another defensible gap.

## Architecture policy

Do not freeze GATv2, the old CIGAT gate, 8 Å graphs, ESM-2 layer 3, C-alpha-only geometry, the old factorized branches, or masked-NLL-only training as requirements.

Reuse established components when they already solve a subproblem. The new architecture should be designed only after a surviving capability gap is demonstrated.

If a gap survives, specify the architecture formally before training:
- exact inputs/outputs;
- binder-only foundation;
- target/interface encoder;
- geometry representation;
- fusion/interaction operator;
- any residue-level contribution/reliability mechanism;
- training objectives;
- design/inference procedure;
- ablations that isolate the claimed new mechanism.

Then run a second exact-mechanism collision audit on that proposed architecture before expensive experiments.

## Evidence rules

- Keep PR #5 and PR #6 negative results intact.
- Keep the original reserved final holdout untouched until the final candidate and evaluation protocol are frozen.
- Do not select architecture on the historical original validation set, which has already been exposed in prior work.
- Use matched inputs, design positions/masks and metrics across serious baselines.
- Separate binder-fold effects from target-sequence effects and target-interface-geometry effects.
- Require prospective family/domain-separated confirmation for any positive claim.
- Report confidence intervals and family-level harm, not only point estimates.
- A lower point NLL alone is not evidence of a meaningful win.
- Masked native-residue reconstruction is not equivalent to binding affinity, docking success or experimentally validated design.

## Current result that must not be overstated

On the 64-complex post-release comparison:
- frozen ESM-2 NLL: 2.701985
- official PST 8M NLL: 2.700833
- pose-wide CIGAT successor NLL: 2.699091

The pose-wide point estimate is about 0.001742 lower than PST, but no robust CIGAT-vs-PST superiority is established. Preserve this as a descriptive result only.

## Deliverables

1. Update the prior-art/capability map with exact citations and a clear collision verdict.
2. Reproduce/use the closest strong baselines that can be evaluated fairly in this repository.
3. Write a one-sentence unsolved capability statement that survives the audit.
4. If no defensible gap exists, say so and refine the question instead of inventing cosmetic complexity.
5. If a gap survives, write a formal successor architecture specification and re-audit that exact mechanism.
6. Only then implement, test and run experiments.
7. Commit and push small checkpoints frequently.
8. Keep a decision log distinguishing established facts, negative results, hypotheses and novelty claims.

Do not merge PR #5 or PR #6 merely to simplify workflow. Do not erase failed experiments. Do not claim novelty until the exact mechanism and independent evidence support it.
