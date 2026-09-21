> Historical background: current implementation status, reading order and decisions are maintained in [the canonical architecture](../ARCHITECTURE.md). Earlier status estimates here are superseded.

# Experiment matrix and decision rules

## Reassessment additions

Include **LM-Design / ByProt** as a required strong structural-adapter design
baseline: [paper](https://proceedings.mlr.press/v202/zheng23a.html),
[code](https://github.com/BytedProtein/ByProt). Its integration is pending; none of
the existing reduced comparators reproduces it.

The reliability study in RESEARCH_DECISION.md is proposed, not run. Compare the
current scalar-gated adapter, the same adapter trained with corruption augmentation,
and a position-specific reliability gate with the same training data and budgets.
Register clean-interface gain, worst-group degradation across corruption levels,
fraction of families harmed, and calibration. Require retained clean gains;
always reverting to base ESM is not success. Use unseen corruption families and
independent geometry sources at test time, degree/distance-matched decoys and an
oracle-quality gate only as a labelled upper bound. Ground-truth quality labels
must not be inference inputs. Repeat GAT vs GATv2 at matched capacity. Do not label
synthetic geometrical decoys as experimentally confirmed nonbinders.

All scientific result cells are **NOT RUN**. Software tests are recorded separately
in VALIDATION.md. Lock the dataset, split hashes and evaluation masks before
training; tune only on validation. Do not select a favorable test seed or target.

## Primary endpoint and comparators

Primary endpoint: per-target-family mean canonical-20 negative log probability
at masked binder interface residues; lower is better. Secondary: top-1 recovery,
perplexity under the same convention, calibration and all-binder recovery.
Use a geometric interface definition fixed before looking at outcomes. For the
MVP this is binder residues with >=1 target C-alpha neighbor within 8 Angstroms;
report sensitivity to an independent heavy-atom interface definition later.

| ID | Model | Information available | What it tests | Delivery status |
|---|---|---|---|---|
| B0 | Frozen ESM-2 8M | Masked binder sequence | Base prior | Runnable |
| B1 | ESMC, checkpoint specified | Same masked binder sequence | Stronger sequence prior; parameter/compute mismatch disclosed | External runner interface |
| B2 | ProteinMPNN | Complex backbone, fixed target chain; sequence visibility documented | Established inverse folding | External runner interface |
| B3 | ESM-2 + cross-interface GAT | Same target/binder/RBF information as proposed | Attention ordering control | Runnable |
| B4 | ESM-2 + cross-interface mean messages | Same target/binder/RBF information | Value of attention at all | Runnable via attention='mean' |
| B5 | ESM-2 + intra-binder structural mean adapter | Masked binder and its backbone only | Value of generic binder structure | Runnable, PST-inspired reduced ablation |
| P | ESM-2 + cross-interface GATv2 | Target sequence, masked binder and cross-interface distances | Main hypothesis | Runnable |
| B6 | Official PST port with a declared conditioning protocol | Document exact topology and sequence inputs | Closest internal-structure prior art | Future integration; B5 is not a replacement |
| B7 | PepMLM-like sequence-conditioned control | Target + masked binder, no coordinates | Value of sequence-level target context | Planned matched small-model retraining |
| B8 | ESM-IF1 / LigandMPNN / RedNet as appropriate | Published structure/task inputs | Stronger task-level comparisons | Planned if resources permit |

Cross-family task results must not imply that unequal input models are controlled
architectural comparisons. B3/P share projections, hidden width, gate and input
features, giving an exact parameter-count match. Mean control has unused scoring
parameters; report effective trainable parameters and optionally tune its value
network to a comparable active parameter budget. B5 sees different geometry and
isolates a different question. Report adapter-only and total parameter counts.

For ProteinMPNN, distinguish order-dependent autoregressive NLL from masked
conditional scoring. An external runner must implement and record a comparable
conditional protocol or report its NLL separately. Do not compare raw NLL values
from incompatible conditioning sets. Generated-sequence recovery can be a common
task metric if visible residues, candidate counts and sampling budgets match.

## Controls and ablations

| Control | Fixed quantities | Intervention | Interpretation |
|---|---|---|---|
| Gate zero | Weights, tokens, graph | Set g=0 | Must exactly recover original ESM logits in eval mode |
| Empty interface | Sequence, backbone weights | Move binder far away | Checks graph access; scientifically easy negative |
| Common rigid transform | All relative geometry and sequence | Rotate/translate both chains together | Must preserve predictions up to floating-point tolerance |
| Matched wrong interface | Sequence, approximately contact count/distance distribution | Relative-chain or interface reassignment decoy | Tests meaningful geometric reliance beyond edge count |
| Target sequence shuffle | Geometry and binder | Shuffle/replace target context with length-matched control | Tests target identity dependence; may be out-of-distribution |
| Geometry-free edges | Sequence, adjacency | Replace distance features by constants | Tests distance information beyond adjacency |
| Interface topology shuffle | Sequence and edge budget | Rewire edges with degree-matched control | Tests relational information; assess induced artifacts |
| Gate learned vs fixed | Adapter architecture | Compare g=0, fixed nonzero and learned g | Tests whether gating helps; monitor collapse to zero |
| Insertion depth | Data, width, steps | k=1,3,5 for 6-layer model | Tests integration depth; choose on validation only |
| Feature representation | Data and protocol | Distance vs later invariant local-orientation features | Tests missing geometric detail; no novelty assumed |
| Backbone scale | Protocol | 8M, then 35M only after pilot | Separates adapter benefit from base capacity |

For masks: begin with fixed 15% canonical binder residues masked for train MLM,
and score the interface subset separately. Ensure training examples contain at
least one mask. Evaluate fixed interface-only masks as a second protocol, plus
fully masked binders as a separate harder distribution. Never select masks using
the model's correctness. Full-mask reconstruction is not automatically full
binder design: interior positions lack direct geometry in the minimal adapter.

## Splits, uncertainty and compute

- Split complexes using homology-connected groups for **both** target and binder,
  not just one chain. Keep duplicate assemblies, chain swaps and all decoys of an
  example together. Start with 30% sequence identity / 80% coverage as an explicit
  proposed clustering rule, then audit structural-family overlap. The exact tool,
  version and alignment settings must be fixed with the manifest.
- Report dataset version, biological assembly policy, coordinate exclusions,
  chain mapping, split counts and cluster size distributions. A temporal holdout
  helps but cannot prove absence from backbone pretraining.
- Use three independent training seeds and identical evaluation masks. Bootstrap
  target-family groups (proposed 2,000 resamples, 95% intervals), not independent
  residues. Report per-family distributions and paired changes, not only pooled
  residue means; label seed variation separately from data uncertainty.
- Record GPU/CPU, dtype, software versions, total and trainable parameters, peak
  memory, wall time, optimizer steps, validation-selection rule and external
  inference budget. Compare equal steps and disclose equal-time tradeoffs.
- Pre-register the primary comparison P vs B0 and mechanistic comparison P vs B3.
  Treat broad ablation searches as exploratory and avoid cherry-picking.

## Pilot success and failure criteria

First require correct gradients/alignment and loss reduction on a tiny training
subset. Then inspect held-out family-level effect sizes. A promising pilot lowers
held-out NLL consistently across seeds and does not gain only on close homologs.
For a confirmatory improvement claim, require the paired family-bootstrap interval
for NLL difference (P minus B0) to lie below zero, and report the effect magnitude.
A claim about GATv2 specifically additionally needs credible P vs B3 gains.

If P and GAT tie, report no evidence for GATv2's task advantage. If true geometry
and matched wrong geometry perform similarly, investigate shortcuts before design
claims. If training improves but held-out performance degrades, check leakage,
overfit and scale before adding modules. If interface-only improvement harms whole
binder quality, report the tradeoff. No threshold here promises affinity gains.

## Later design evaluation

Use the same held-out generated backbone pool and equal sequence budgets for all
methods. Record sampling temperature, decoding schedule, diversity and sequence
recovery separately. Assess independent predicted fold/interface consistency,
clashes and uncertainty; avoid selecting and evaluating with the same predictor.
Compute hit rates only against an explicitly defined criterion and denominator.
Predicted structure confidence is not measured binding. A tubulin case study, if
pursued, is exploratory and cannot replace diverse held-out target validation.
