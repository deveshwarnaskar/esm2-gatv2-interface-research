> Historical background: current implementation status, reading order and decisions are maintained in [the canonical architecture](../ARCHITECTURE.md). Earlier status estimates here are superseded.

# Project specification: cross-interface ESM-2

This specifies the **implemented reference prototype**. Read
[RESEARCH_DECISION.md](RESEARCH_DECISION.md) for the reassessed research direction
and proposed, not-yet-implemented reliability extension. The new standalone
repository contains only research code; the older tutorials remain elsewhere.

## Question and scope

Can a small geometry-conditioned adapter improve masked binder-interface residue
prediction over a frozen ESM-2 prior on complexes with unseen target families?
Does dynamic graph attention help beyond matched GAT, mean messages and binder-only
structure? This is a computational hypothesis, not a claim of improved affinity.

The delivered milestone is a minimum research scaffold and auditable experimental
plan. Real-complex ingestion, large-scale training, full external baselines and
wet-lab validation are separate milestones. RFdiffusion is a later source of
candidate backbones; it is not required for the first experiment.

## Architecture

```mermaid
flowchart TD
  T[Target sequence] --> TE[Frozen ESM-2 through layer k]
  B[Masked binder sequence] --> BE[Frozen ESM-2 through layer k]
  X[Aligned target and binder C-alpha coordinates] --> G[Distance graph and RBF edge features]
  TE --> A[One target-to-binder GATv2 adapter]
  BE --> A
  G --> A
  A --> R[Gated residual on binder residue states]
  BE --> R
  R --> L[Remaining frozen ESM-2 layers]
  L --> H[Original frozen ESM-2 LM head]
  H --> P[Binder amino-acid logits]
  P --> CE[Cross entropy at masked binder positions]
```

| Choice | Initial specification |
|---|---|
| Backbone | `fair-esm==2.0.0`, official `esm2_t6_8M_UR50D`, 6 layers, width 320 |
| Insertion | After layer 3, one-based; layers 4–6 remain downstream |
| Trainable module | Single-head bipartite attention, hidden width 64; projections plus scalar gate |
| Direction | Target sources -> binder receivers only |
| Target encoding | Independent frozen forward; same insertion-depth representation; detached |
| Edge definition | C-alpha distance <= 8 Angstroms, every qualifying pair |
| Edge features | 16 Gaussian RBF distance features, centers 0–8 Angstroms |
| Gate | `tanh(g)`, trainable scalar initialized exactly to zero |
| Loss | Mean masked binder full-vocabulary cross entropy |
| Batch | One complex, unpadded chains, canonical residues and binder MASK tokens |
| Optimizer proposal | AdamW on adapter parameters only, initial LR 1e-3, validate 1e-4/1e-3 |
| Seed proposal | 7, 17, 27; identical masks and data splits across methods |

The target forward currently computes all layers for code simplicity, although
only layer k is used. Target caching is future optimization, keyed by checkpoint,
sequence, layer, dtype and tokenizer version. Never cache unmasked binder states.

## Input and output contract

Target and binder are separately tokenized. Each `[1,N+2]` integer tensor contains
BOS, N residues and EOS. Graph residue 0 maps to token 1. The graph stores source
target and destination binder residue indices, never raw PDB residue numbers.
Coordinates have shape `[N,3]`, are finite floats in Angstroms and use the same
complex frame. Missing residues must be removed consistently from sequence and
coordinates, with the alignment retained in metadata. Unknown/noncanonical
residues, missing coordinates, padding and multiple chains per role require an
explicit preprocessing policy before extending this MVP; they are not silently
interpreted as valid geometry.

`InterfaceESM.forward` returns `[1,Nb+2,V]` raw logits, including boundary tokens.
Loss and metrics exclude boundaries. Canonical-20 evaluation renormalizes only
the 20 amino-acid columns and reports this convention. Sequence-only models and
structure-aware models receive different information; report both within-family
controls and task-level comparisons openly.

## Planned real-data manifest (not yet an implemented loader)

Use non-pathogen benchmark complexes for the initial validation. Each record
must contain: dataset/version, structure hash, PDB/assembly identifier, deposition
date, target/binder chain identifiers, target/binder sequences, aligned residue
IDs (including insertion codes), C-alpha coordinates, optional full-backbone
coordinates for external baselines, observed-residue masks, target and binder
cluster IDs, split, and provenance/license. Store known bound structures
separately from predicted/generated structures.

Begin with a documented PDB-derived benchmark such as
[PINDER](https://github.com/pinder-org/pinder), after validating its native split
and adding sequence/family leakage checks suited to this task. Do not randomly
split residues. Group connected components sharing either target or binder
homology clusters, complex duplicates or assemblies. Pre-register clustering
thresholds, coverage constraints and a more stringent structural-family check.
Check temporal holdouts separately; pretrained ESM sequence exposure cannot be
fully excluded. Count and publish every exclusion and any remaining overlap.

Mask binder tokens before encoding. Exclude binder native side-chain identities,
residue-type-derived properties and unmasked embeddings from input features.
Native backbone geometry is legitimate inverse-folding input but can differ
substantially from generated backbone geometry. Report that distribution shift.

## Milestones and decision gates

1. **Mechanism:** unit and official-checkpoint tests pass; frozen gradient flow,
   zero gate, empty graph, invariant geometry and direct target immutability hold.
2. **Data:** curated small real-complex subset with verified alignment, immutable
   split manifest, duplicate checks and visual spot checks. No performance claim
   until this exists.
3. **Pilot:** overfit a tiny training subset to debug; then run held-out comparison
   against base ESM-2 and parameter-matched controls. Tiny-subset overfitting is
   diagnostic only. Stop if masking/alignment or graph reliance fails.
4. **Benchmark:** all required baselines, three seeds, target-family aggregation,
   confidence intervals, runtime/memory and intervention controls.
5. **Design follow-up:** on fixed candidate backbones, compare sampling protocols
   and independent structural assessments. Experimental binding is separate.

A roughly three-week schedule can target milestones 1–3, depending on compute and
data readiness; it cannot guarantee completion of publication-quality benchmarks.
Suggested allocation: days 1–3 code comprehension/tests, 4–7 data/alignment/splits,
8–12 pilot, 13–17 controls/baselines, 18–21 analysis and honest reporting.

## Explicit limits

This is not a general-purpose structure generator, not full inverse folding for
every binder position, and not yet a sequence sampling pipeline. Non-interface
positions get no direct structural message; remaining ESM attention can spread
interface information. Distance-only graphs cannot encode chirality or detailed
side-chain chemistry. The scalar gate is intentionally simpler than a learned
per-residue gate. No biological effectiveness follows from passing software tests.

Tubulin/longevity is optional future case-study context after primary validation.
It has no role in selecting hyperparameters or claiming therapeutic benefit.
