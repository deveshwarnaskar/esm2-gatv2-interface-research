> Historical background: current implementation status, reading order and decisions are maintained in [the canonical architecture](../ARCHITECTURE.md). Earlier status estimates here are superseded.

# Paper outline (conditional on results)

Reassessment: LM-Design / ByProt must be added to related work and strong baselines.
If the proposed reliability study succeeds, restructure the paper around the
clean-geometry benefit versus erroneous-geometry harm tradeoff described in
RESEARCH_DECISION.md. That study has not run and its extension is not implemented.

Working title: **Testing sparse cross-interface adapters in frozen protein
language models for binder residue prediction**.

## Abstract template

State the conditional prediction problem, frozen backbone, internal directed
geometry adapter and leakage-controlled evaluation. Insert actual dataset sizes,
effect sizes, uncertainty and compute only after experiments. State negative
findings and information differences. No placeholder is a measured result.

## 1. Introduction

Explain why a sequence prior may miss the particular target surface. Distinguish
masked reconstruction, inverse folding, sequence generation and binding. State
one falsifiable question; avoid proposing a universal replacement for ESMC.

## 2. Related work

Use NOVELTY_AUDIT.md: ESM-GearNet / PST / SPURS / ProSST for sequence–structure
fusion; MINT / PepMLM for interaction/target conditioning; ProteinMPNN / LigandMPNN /
ESM-IF1 / RedNet for conditional design; DR-GATv2 and public GATv2 design code for
graph applications. Update the 2026 search before submission. Do not label absent
features with an unsupported cross or present an unverified feature matrix as
proof of novelty.

## 3. Method

Give the exact conditional distribution, residue/token mapping, graph cutoff/RBF
definition, asymmetric message equations, insertion depth and gate initialization.
Explain why frozen downstream layers retain autograd. Distinguish implementation
extensions from published GATv2. Give parameter counts, computational costs and
what information is omitted (orientation, binder interior, side chains).

## 4. Data and experimental protocol

Describe complex provenance, alignment, missing atoms, sequence/family clusters,
temporal holdout, pretraining overlap limitations and data licenses. Document mask
selection and input visibility. Include all baselines with their exact adaptation
status; the PST-inspired mean comparator cannot be renamed PST.

## 5. Results (all pending)

| Planned table/figure | Required evidence |
|---|---|
| Figure 1: architecture | Where graph messages enter ESM and which parameters train |
| Table 1: benchmark | Per-family NLL/recovery, paired uncertainty and all seeds |
| Table 2: compute | Total/trainable parameters, time, memory and sampling budget |
| Figure 2: intervention controls | True/matched-decoy geometry, target changes and common rotations |
| Figure 3: ablations | GAT vs GATv2 vs mean, insertion depth, geometry representation |
| Figure 4: failure analysis | Target families/geometry noise where the method fails |
| Optional Table 3 | Independent design follow-up, explicitly computational or experimental |

The unit tests belong in implementation validation, not the biological results
table. A change in logits cannot populate a “better binder” result cell.

## 6. Discussion and limitations

Discuss statistical utility versus actual binding, dataset dependence, backbone
pretraining overlap, the tiny model, asymmetric assumptions and missing geometric
detail. If GATv2 does not beat GAT, remove claims that dynamic attention is the
driver. If the adapter fails on held-out families, report that outcome and revise
the research question rather than hide it.

## 7. Reproducibility and appendices

Release code/config/split hashes, source versions, seed-level metrics and baseline
adapters subject to data/model licenses. Include zero-gate and invariance tests,
mask-leakage checks, gradient sanity checks and failed runs with explanations.
Optional tubulin/longevity material belongs in an explicitly speculative case-study
appendix; no therapeutic, rejuvenation or lifespan claim follows from this work.

## Submission readiness checklist

Require a real held-out dataset, complete strong baselines, auditable novelty
wording, uncertainty, compute disclosure and reproducible artifacts. These are
criteria for assessing readiness, not a guarantee of acceptance. This scaffold
does not yet meet them.
