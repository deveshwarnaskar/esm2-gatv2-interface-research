> Historical background: current implementation status, reading order and decisions are maintained in [the canonical architecture](../ARCHITECTURE.md). Earlier status estimates here are superseded.

# Research reassessment — 2026-09-21

## Decision

Keep ESM-2 and GATv2. Keep the working adapter as the **reference model**, not as
an already successful invention. Focus the next study on the reliability of
interface conditioning: useful geometry should help; misleading geometry should
not automatically override a competent sequence prior.

The first audit was incomplete: **LM-Design is directly relevant prior art**.
Its [ICML 2023 paper](https://proceedings.mlr.press/v202/zheng23a.html) introduces
structural adapters for protein language models and evaluates protein sequence
design, including complexes. [ByProt](https://github.com/BytedProtein/ByProt) is
the official implementation. This means “a structural adapter makes a PLM design
sequences” is already established, not merely adjacent representation learning.
Any serious comparison must include an appropriate LM-Design implementation.

## Why the current prototype is insufficient

1. It is untrained. Changing logits is not improving them.
2. It sees only C-alpha distances across the interface. Those omit orientation,
   chirality, local binder packing and side-chain interactions.
3. A global scalar gate cannot choose different reliance on geometry for different
   positions or examples. A zero-initialized gate helps initialization, but does
   not learn reliability by itself.
4. Native-complex reconstruction can look good while failing on generated or
   incorrectly docked backbones. That shift is central to downstream usefulness.
5. GATv2's theoretical expressivity does not guarantee a task advantage over GAT.

## Proposed contribution to investigate

Question: **Can a parameter-efficient ESM-2/GATv2 adapter learn when explicit
target-interface geometry is useful, retaining gains on accurate interfaces while
reducing degradation under plausible docking/backbone errors?**

The contribution, if successful, would be measured reliability under controlled
distribution shifts and a demonstrated reason to use dynamic graph attention.
It would not be the first structural adapter or first uncertainty-aware PLM.
[PROSOUNDS (2026)](https://doi.org/10.1093/bioinformatics/btag436) already studies
uncertainty-weighted PLM steering for property optimization. Its setting differs,
but “uncertainty-aware steering” by itself is not a novelty claim either.

## Stage A: establish whether there is a problem worth solving

Train the existing adapter and information-matched GAT/mean controls on real
complexes. Evaluate unseen target and binder families. Measure correct-geometry
gain and degradation under relative-chain perturbations, locally perturbed
backbones and plausible incorrect interfaces. Common rotation/translation is an
invariance control, never a negative example.

Use paired differences against frozen ESM-2 on exactly the same sequences/masks.
Separate training augmentation from held-out corruption families. Include decoys
that approximately preserve contact counts and distance distributions; otherwise
the model can detect “few edges” rather than an incorrect interface. Synthetic
decoy compatibility labels are not experimental nonbinding labels.

If the adapter gives no reproducible benefit on reliable geometry, debug the data
and representation first. Do not add a complicated reliability system to a model
with no demonstrated utility.

## Stage B: one controlled extension, if Stage A supports it

The following is a **design proposal**, not implemented code:

`h'_i = h_i + tanh(g0) * sigmoid(r_i) * delta_i`

`delta_i` remains a target-to-binder GATv2 update. A small shared network predicts
position-specific reliance `r_i` from masked binder state, graph messages and
inference-available geometry-quality features. The scalar `g0` still starts at
zero. Do not use ground-truth docking RMSD, native sequence correctness, test labels
or predictor confidence unavailable at inference as inputs. An oracle quality gate
can be a labelled upper-bound experiment only.

Candidate quality features include backbone/edge consistency or confidence from
an independent structure source when available for both training and inference.
First test whether they predict adapter benefit on validation, using a held-out
calibration partition. Entropy alone is not a reliable quality label: a confident
ESM model can be wrong. Gate values are not calibrated probabilities without
separate calibration evidence.

Train masked reconstruction on clean and perturbed inputs. A tentative auxiliary
regularizer may constrain departures from the sequence-only distribution on
clearly unreliable synthetic examples. Tune its weight only on validation and
report the failure mode where it forces the adapter to ignore geometry. Do not
assume the sequence-only prediction is the correct label. Compare against simple
corruption augmentation and fixed/learned scalar gates before crediting the
position-specific gate.

## Richer geometry is a separate ablation

If C-alpha information is limiting, add backbone-local invariant orientations
from valid N/CA/C frames, with missing/degenerate frames explicitly masked, and
consider a separate intra-binder GATv2 path. Cross-interface target messages and
intra-binder packing messages should remain separable for attribution. These are
well-established geometric modeling ideas, not claims of originality. Add one
change at a time; match backbone, data, training budget and active parameter count.

## What would count as a strong result?

- Reproducible held-out benefit on accurate interfaces, with per-family uncertainty.
- A better tradeoff between clean-interface gain and corrupted-interface harm than
  the scalar adapter, augmented-training control and published structure adapters.
- Results on independent geometry sources, not only the corruption used in training.
- Evidence that GATv2 adds value over GAT, or an honest negative conclusion.
- Competitive task-level comparisons against ProteinMPNN and LM-Design with input
  and compute differences disclosed; independent design follow-up afterward.

Plot clean NLL improvement against worst-group NLL degradation over a registered
set of corruption levels. Also report the fraction of target families harmed,
calibration and runtime. The exact metric suite and controls go in the experiment
matrix before results are examined. Choosing no update for every example is not
success: it simply recovers ESM-2 and must fail the clean-gain criterion.

This is a more precise and useful research program than promising a “brilliant”
architecture. Its novelty and merit remain contingent on deeper prior-art review
and results. Do not infer binding affinity or biological benefit from MLM metrics.
