# CIGAT-ESM2 Research Architecture and Non-de-novo MVP

> **Canonical architecture document.**
>
> This file is the single source of truth for the research architecture. Do not create additional "final plan", "v2 architecture", or duplicate roadmap documents. If the architecture changes because an experiment falsifies an assumption, update this file and record the reason in git history.
>
> **Status on 2026-09-21:** reference core, real-data trainer, reproducible pilots and real CA-ProteinMPNN evaluation exist. Optional N/CA/C frames have now been implemented for the expanded experiment. Matched plausible decoys and counterfactual training remain conditional research work. No first-ever claim or demonstrated scientific improvement is established.

---

## 1. Project in one sentence

**CIGAT-ESM2 (Counterfactual Interface Graph-Attention Adaptation of ESM-2)** asks whether explicit target-binder 3-D interface geometry should be allowed to change ESM-2's amino-acid predictions, and proposes training the model to benefit from correct geometry more than from carefully matched plausible-but-wrong geometry.

The core model is deliberately simple:

```text
frozen ESM-2 layers 1..k
        |
        v
binder hidden states h_i
        |
        |      target hidden states + interface geometry
        |                        |
        +------------------------v
                        asymmetric GATv2
                              |
                              v
                         delta h_i
                              |
                        zero-start gate
                              |
                              v
                        h_i' = h_i + update
                              |
                              v
                    frozen ESM-2 layers k+1..L
                              |
                              v
                    original ESM-2 LM head
                              |
                              v
                  amino-acid logits at binder positions
```

The **research contribution to test** is not "ESM-2 + GATv2". That broad combination is not sufficiently novel. The candidate contribution is the **same-sequence counterfactual interface-geometry training and evaluation protocol** described below.

---

## 2. Scientific question

### Primary question

> Given the same target sequence, the same binder sequence, and the same masked binder residue, can an internal target-to-binder GATv2 intervention make ESM-2 use a correct interface geometry more profitably than a matched plausible-but-wrong interface geometry?

### De novo follow-up question

> If the model learns that distinction on experimental complexes, does the learned geometry utility transfer from experimental holo structures to apo, predicted, perturbed, and ultimately generated de novo backbones?

### What this is not

- Not a claim that ESM-2 + a structural adapter is new.
- Not a replacement for RFdiffusion.
- Not a replacement for ProteinMPNN.
- Not a general protein foundation model.
- Not a direct predictor of experimental affinity.
- Not evidence of binding merely because masked-residue recovery improves.

---

## 3. Beginner glossary

**Protein language model (PLM):** a neural network trained on protein sequences. ESM-2 is a masked language model: some amino acids are hidden and the model predicts them from context.

**Logit:** the raw model score for an amino-acid choice before softmax converts scores into probabilities.

**Hidden state:** the vector representation of a residue inside a Transformer layer. For ESM-2 8M, each residue has a hidden vector of width 320.

**Transformer layer:** a block containing attention, feed-forward layers, residual connections, and normalization. In this project the graph update is inserted between ESM-2 Transformer layers.

**Graph:** residues are nodes; selected residue-residue relationships are edges.

**Interface:** the region where target and binder residues are spatially close.

**GAT:** Graph Attention Network.

**GATv2:** a more expressive graph-attention mechanism in which neighbor ranking can depend dynamically on the query node. Read Brody et al. 2022 when reading `adapter.py`.

**Asymmetric target -> binder graph:** target residues send messages to binder residues. Binder states are modified; target states are context.

**RBF (radial basis function):** a smooth multi-number encoding of a distance. Instead of one value such as 5.2 Angstrom, the model receives activation across several distance centers.

**Invariant geometry:** features that do not change when the entire complex is translated or rotated.

**Counterfactual geometry:** a hypothetical alternative interface geometry for the same sequence pair. The sequences remain fixed; geometry changes.

**Geometry utility:** how much the graph-conditioned model improves the log-probability of the true residue relative to plain ESM-2.

**Inverse folding:** designing a sequence compatible with a given backbone structure.

**Holo:** bound experimental structure.

**Apo:** unbound structure.

**De novo backbone:** a newly generated protein backbone, e.g. from RFdiffusion.

**Leakage:** information from train examples accidentally appearing in validation/test via duplicated or homologous proteins/interfaces.

---

## 4. What is already implemented

### 4.1 Reference model on `main`

The following already exist and are tested:

- `src/interface_esm/graph.py`
  - sparse target -> binder interface graph
  - CA distance cutoff
  - Gaussian RBF edge features
  - rigid-body invariant by construction
- `src/interface_esm/adapter.py`
  - mean-message control
  - matched GAT control
  - GATv2 mode
  - edge-conditioned values
  - zero-initialized scalar residual gate
- `src/interface_esm/model.py`
  - official ESM-2 backbone
  - real intervention inside ESM-2 via an intermediate Transformer forward hook
  - target encoded as frozen context
  - binder hidden states replaced after graph update
  - remaining ESM-2 layers and original LM head produce logits
- `src/interface_esm/objectives.py`
  - explicit binder masking
  - masked cross-entropy without unmasked-label leakage
- `src/interface_esm/baselines.py`
  - plain ESM-2
  - mean/GAT/GATv2 wrappers
  - deliberately limited structural comparator
  - external baseline interfaces for ESMC/ProteinMPNN

The core software tests verify:

- zero gate exactly recovers base ESM-2 logits
- opening the gate changes binder logits
- graph edge order does not matter
- rigid-body translation/rotation invariance for current distance features
- frozen ESM-2 gets no parameter gradients
- adapter receives gradients
- missing graph neighbors produce identity updates
- controlled GATv2 example can reverse neighbor ranking with query while matched GAT cannot

### 4.2 Merged real-data slice

Branch: `research/real-data-slice`

Merged PR: **#1 - Add real PINDER complex path through unchanged CIGAT-ESM2**

Already added:

```text
src/interface_esm/data/
    __init__.py
    alignment.py
    interfaces.py
    pinder.py
    splits.py

tests/test_data_slice.py
```

The merged slice records a real opt-in PINDER fixture test using official ESM-2 8M. The PR reports:

- 223 target residues
- 46 binder residues
- 48 target-binder graph edges
- 11 masked interface positions
- zero gate == plain ESM-2
- open gate changes logits
- empty graph restores plain ESM-2
- masked loss backpropagates to adapter but not ESM-2
- 27 tests passing with real-data/pretrained opt-in

This is **wiring evidence**, not yet evidence that the model is better.

---

## 5. Completion accounting and evidence boundary

The original pre-edit audit used 20 equally weighted work packages: 5 DONE
(25%), 4 PARTIAL (20%), 11 NOT STARTED (55%). These are counts, not research
quality, remaining time, acceptance probability or scientific novelty percentages.
The current ledger and executed results are in section 28. Do not reuse older
rough completion estimates from conversations or historical project documents.

A passing zero-gate test proves identity to the base model at initialization.
A graph-sensitive logit test proves an executable path. Neither proves that
geometry improves held-out native residue prediction. A tiny benchmark also
cannot prove that learned sequences bind or that a research paper is publishable.

## 6. End-to-end architecture: real-complex training phase

RFdiffusion is **not needed for the first scientific phase**. We first learn and validate the core model on known real complexes.

### Stage A0 - raw dataset record

Recommended starting source: PINDER/PDB-derived complexes.

**Input**

```python
Pinder record / local complex files
target chain identity
binder chain identity
split metadata
cluster / homology metadata
```

**Output**

```python
PinderPair(
    target=AlignedChain(...),
    binder=AlignedChain(...),
    split=...,
    provenance=...
)
```

Relevant local file:

`src/interface_esm/data/pinder.py`

PINDER source:

https://github.com/pinder-org/pinder

Why PINDER is useful: its resource contains holo, apo, and predicted partner structures and interface-aware benchmark splits, which directly supports the later robustness question.

---

### Stage A1 - residue/coordinate alignment

For each chain, preserve:

```text
sequence position i
<-> PDB residue identifier
<-> amino-acid identity
<-> N coordinate
<-> CA coordinate
<-> C coordinate
<-> atom-validity mask
```

**Input**

```python
PDB/mmCIF chain
optional explicit full sequence
optional explicit author residue mapping
```

**Output tensor contract**

```python
sequence:   str length L
backbone:   FloatTensor[L, 3, 3]
atom_mask:  BoolTensor[L, 3]

atom axis = [N, CA, C]
```

Relevant local file:

`src/interface_esm/data/alignment.py`

Do not silently invent coordinates for unresolved residues.

---

### Stage A2 - interface graph

Current MVP uses observed CA coordinates.

For target residue j and binder residue i:

```math
d_{ji} = ||x_j - x_i||_2
```

Add an edge when:

```math
d_{ji} <= d_cutoff
```

Current default:

```text
d_cutoff = 8 Angstrom
RBF features = 16
```

**Input**

```python
target_ca: FloatTensor[Nt, 3]
binder_ca: FloatTensor[Nb, 3]
```

**Output**

```python
edge_index:    LongTensor[2, E]
edge_features: FloatTensor[E, 16]
n_target:      int
n_binder:      int
```

Direction:

```text
edge_index[0] = target source residue
edge_index[1] = binder receiver residue
```

Relevant local file:

`src/interface_esm/graph.py`

---

### Stage A3 - select binder interface residues to mask

A binder residue is an MVP interface residue if it receives at least one target edge.

**Input**

```python
graph.edge_index
binder full sequence
```

**Output**

```python
interface_mask: BoolTensor[Nb]
```

For diagnostic code the current slice masks all binder CA-interface residues. For real training, use a configurable masking policy so the task does not become unrealistically difficult and so masking protocol is identical across baselines.

Recommended later policy:

```text
sample 1..K binder interface residues per example
or sample a fixed fraction of interface residues
record the mask seed
```

Relevant local file:

`src/interface_esm/data/interfaces.py`

---

### Stage A4 - ESM-2 tokenization

**Input**

```text
target sequence: length Nt
binder sequence: length Nb
binder mask positions
```

**Output**

```python
target_tokens:       LongTensor[1, Nt + 2]
binder_labels:       LongTensor[1, Nb + 2]
masked_binder_tokens:LongTensor[1, Nb + 2]
```

The +2 positions are ESM beginning/end tokens.

Important leakage rule:

**binder residues must be masked before their hidden states are computed.**

Relevant source:

https://github.com/facebookresearch/esm/blob/main/esm/data.py

---

### Stage A5 - frozen ESM-2 through insertion layer

Let the ESM-2 insertion layer be k.

Current 8M prototype:

```text
ESM2_t6_8M_UR50D
6 Transformer layers
hidden width D = 320
adapter inserted after layer 3
```

**Target path**

```python
target_tokens
    -> frozen ESM-2
    -> target_hidden: FloatTensor[Nt, D]
```

Target hidden states are detached context.

**Binder path**

```python
masked_binder_tokens
    -> frozen ESM-2 layers 1..k
    -> binder_hidden: FloatTensor[Nb, D]
```

Relevant local file:

`src/interface_esm/model.py`

Relevant upstream files, read only when you reach this local file:

- https://github.com/facebookresearch/esm/blob/main/esm/model/esm2.py
- https://github.com/facebookresearch/esm/blob/main/esm/modules.py
- https://github.com/facebookresearch/esm/blob/main/esm/multihead_attention.py

---

### Stage A6 - asymmetric GATv2 interface update

For binder residue i and target neighbor j, the reference implementation forms:

```math
q_i = W_q h_i
k_j = W_k h_j
g_{ji} = W_e phi_{ji}
```

GATv2-style score:

```math
s_{ji} = a^T LeakyReLU(q_i + k_j + g_{ji})
```

Neighbor softmax for each binder receiver i:

```math
alpha_{ji} = softmax_{j in N(i)}(s_{ji})
```

Value/message:

```math
v_{ji} = W_v h_j + W_{ev} phi_{ji}
```

Aggregate:

```math
m_i = sum_{j in N(i)} alpha_{ji} v_{ji}
```

Project to ESM hidden width:

```math
Delta h_i = W_o m_i
```

Zero-start residual:

```math
h'_i = h_i + tanh(g) Delta h_i
```

where scalar g is initialized to exactly zero.

**Input**

```python
binder_hidden: FloatTensor[Nb, D]
target_hidden: FloatTensor[Nt, D]
edge_index:    LongTensor[2, E]
edge_features: FloatTensor[E, R]
```

**Output**

```python
updated_binder_hidden: FloatTensor[Nb, D]
```

Relevant local file:

`src/interface_esm/adapter.py`

Original GATv2 paper/code:

- https://arxiv.org/abs/2105.14491
- https://github.com/tech-srl/how_attentive_are_gats

The edge-conditioned value term is a project extension and should not be attributed to the original GATv2 paper.

---

### Stage A7 - remaining ESM-2 and original LM head

Replace only binder residue hidden rows after layer k.

Then:

```python
updated binder hidden
    -> frozen ESM-2 layers k+1..L
    -> final layer norm
    -> original ESM-2 LM head
    -> logits
```

**Output**

```python
logits: FloatTensor[1, Nb + 2, V]
```

where V is the ESM vocabulary size.

The graph therefore changes **ESM-2 amino-acid logits**, not merely a downstream classifier.

---

### Stage A8 - first training objective

For masked binder positions M:

```math
L_MLM = - (1 / |M|) sum_{i in M} log P(a_i^true)
```

**Input**

```python
logits
native binder labels
interface mask
```

**Output**

```python
scalar loss
```

Relevant local file:

`src/interface_esm/objectives.py`

First benchmark compares on the exact same examples/masks:

```text
plain ESM-2
ESM-2 + mean messages
ESM-2 + GAT
ESM-2 + GATv2
```

Metrics:

```text
Top-1 residue recovery
Top-5 residue recovery
NLL
perplexity
per-target-family aggregate
runtime
peak memory
```

Do not add the counterfactual objective until the clean-geometry baseline works.

---

## 7. Final research extension: counterfactual geometry utility

This is the main candidate contribution.

For the same target/binder sequence pair and the same masked binder positions, construct:

```text
G+  = correct / high-quality interface geometry
G-  = plausible wrong interface geometry
```

Nothing else changes.

### Base ESM-2 log-probability

For the native amino acid a_i:

```math
b_i = log P_ESM2(a_i | S_without_i)
```

### Graph-conditioned log-probability

```math
c_i(G) = log P_CIGAT(a_i | S_without_i, T, G)
```

### Geometry utility

```math
U_i(G) = c_i(G) - b_i
```

Interpretation:

```text
U > 0  geometry helped relative to ESM-2
U = 0  geometry added no benefit
U < 0  geometry harmed the true-residue prediction
```

We want:

```math
U(G+) > U(G-)
```

### Counterfactual margin loss

```math
L_CF = max(0, m - U(G+) + U(G-))
```

Total initial research loss:

```math
L = L_MLM + lambda_CF L_CF
```

Do not add more losses until this has been tested.

---

## 8. Counterfactual decoy requirements

A bad negative:

```text
move binder 100 Angstrom away
```

The model could solve that from missing edges.

A useful negative should preserve coarse statistics while breaking the correct interface relationship.

Target properties to approximately match between G+ and G-:

```text
binder length
target/binder sequences
masked positions
number of interface residues
number of graph edges / contacts
distance histogram
interface size
reasonable backbone geometry
```

Candidate negative sources:

1. matched rigid-body docking decoys
2. contact-count-matched relative-chain perturbations
3. apo-derived alternative geometry
4. predicted partner geometry
5. later, generated/backbone-design geometry

Counterfactual generation must be deterministic from a recorded seed/config and split-aware.

Planned modules:

```text
src/interface_esm/counterfactual/
    decoys.py
    matching.py
    utility.py
```

---

## 9. Richer geometry - controlled response to the distance-only pilot

The updated research decision allows testing richer geometry BEFORE a positive
CA-only result: six training complexes cannot justify rejecting geometry.
The reference graph/model/adapter remain unchanged. Optional `geometry.py`
appends orientation features, selected by `TrainConfig.geometry="frames"`.

For a residue, let x=C-CA, e1=x/||x||. Remove the component of N-CA along e1:
y=(N-CA)-dot(N-CA,e1)e1, then e2=y/||y|| and e3=cross(e1,e2).
F=[e1,e2,e3] has basis vectors as COLUMNS. Missing or nearly collinear
N/CA/C coordinates invalidate that frame; output zeros plus validity bits.
Never fabricate an orientation for an unresolved backbone.

For edge j(target) -> i(binder), u=(CA_i-CA_j)/||CA_i-CA_j||. Append:

```text
16 CA radial basis features
 3 target-frame displacement coordinates: F_t^T u
 3 binder-frame reverse displacement coordinates: F_b^T (-u)
 9 relative orientation entries: flatten(F_t^T F_b)
 2 frame-validity flags
33 total edge features
```

All contacts and mask eligibility remain the CA-based reference definition.
Common proper rotations Q preserve (QF)^T(Qu)=F^T u and relative orientation.
Unlike distances alone, cross-product frame features can distinguish mirror
images. This is established geometric engineering, not our novelty claim.
See [ProteinMPNN](https://github.com/dauparas/ProteinMPNN) and the
[AlphaFold methods](https://doi.org/10.1038/s41586-021-03819-2).

Use exactly the same expanded manifest, masks, three seeds and training budget
for CA and frames; within each, run plain ESM-2/mean/GAT/GATv2. This is exploratory
because the original test examples have already been inspected. A later genuinely
untouched confirmation set is required even if this experiment becomes positive.
Counterfactual learning remains conditional on reproducible useful geometry.

## 10. Data splits and leakage control

Never randomly split residues from the same complex across train/test.

Minimum split rules:

- no exact complex duplicate across splits
- no exact sequence duplicate across splits
- no shared PINDER interface cluster across splits
- no high-homology target group across splits
- no high-homology binder group across splits
- chain swapping must not evade homology checks
- report temporal/pretraining limitations separately

The current `splits.py` validates supplied homology groups but does not compute them.

Future curation needs a reproducible clustering pipeline, e.g. MMseqs2 + structural/interface checks.

PINDER source:

https://github.com/pinder-org/pinder

MMseqs2 source:

https://github.com/soedinglab/MMseqs2

---

## 11. ESM-2 model-size plan

The currently tested checkpoint is:

```text
esm2_t6_8M_UR50D
```

This is for learning, debugging, CPU tests, and rapid iteration.

Planned scaling:

```text
8M   -> software/debug pilot
35M  -> first larger real-data run
150M -> serious scientific pilot
650M -> final comparison if compute permits
```

The scientific question should include whether geometry utility changes as the base sequence model becomes stronger.

Do not call an 8M prototype "better than ESMC" based on one task.

---

## 12. Strong baselines and closest prior art

### Required internal controls

```text
plain ESM-2
mean-message adapter
GAT adapter
GATv2 adapter
GATv2 + counterfactual training
```

### Required task-level external baselines

At minimum:

- ProteinMPNN
- ESM-IF1
- LM-Design / ByProt
- ESMC sequence baseline where appropriate

Additional close methods depending on task/availability:

- PST
- MULAN
- SPURS
- ProSST
- MINT
- PepMLM
- SurfDesign
- EvoStruct
- RedNet
- Refold

Do not compare raw NLLs across models with different normalization/decoding protocols unless the metric is made equivalent.

---

## 13. Novelty audit - current result

**Audit date: 2026-09-21.**

The following are already prior art and must not be claimed as novel:

### Structural adapters / PLM + structure

- LM-Design: structure-informed language-model adapters for inverse folding and complex sequence design.
  - https://proceedings.mlr.press/v202/zheng23a.html
  - https://github.com/BytedProtein/ByProt
- PST: GNN structural information injected into ESM-2 attention Q/K/V.
  - https://github.com/BorgwardtLab/PST
- MULAN: lightweight structural adapter on ESM-2 using structural angles.
  - https://pmc.ncbi.nlm.nih.gov/articles/PMC12452268/
  - https://github.com/DFrolova/MULAN
- SPURS: ProteinMPNN structural features rewired into ESM-2 for stability prediction.
  - https://www.nature.com/articles/s41467-025-67609-4
- ProSST: sequence + quantized-structure tokens with disentangled attention.
  - https://www.biorxiv.org/content/10.1101/2024.04.15.589672v3

### Multi-chain / target-conditioned language modeling

- MINT: ESM-2 backbone with cross-chain attention for protein-protein interactions.
  - https://www.nature.com/articles/s41467-025-67971-3
- PepMLM: target-sequence-conditioned peptide-binder generation from ESM-2.
  - https://doi.org/10.1038/s41587-025-02761-2
- Paired protein language modeling for PPIs exists in 2026 and must be considered in sequence-only pair baselines.
  - https://www.nature.com/articles/s41467-026-70457-5

### Inverse folding and complex-conditioned sequence design

- ProteinMPNN: backbone-conditioned sequence design.
  - https://github.com/dauparas/ProteinMPNN
- LigandMPNN: richer atomic-context-conditioned sequence design.
  - https://github.com/dauparas/LigandMPNN
- ESM-IF1: multichain inverse folding conditioned on complex backbone structure.
  - https://github.com/facebookresearch/esm/tree/main/examples/inverse_folding
- SurfDesign: equivariant surface geometry + pretrained PLMs, including multichain/binder-oriented design.
  - https://github.com/smiles724/SurfDesign
- EvoStruct: frozen PLM + 3-D equivariant GNN via cross-attention for antigen-conditioned antibody CDR design.
  - https://arxiv.org/abs/2605.21485

### Reliability / contrastive / decoy-adjacent ideas

- Refold: Dynamic Utility Gate for controlling unreliable structural-prior injection in inverse folding.
  - https://arxiv.org/abs/2603.14350
- RedNet: target-aware graph sequence redesign with contrastive decoding for specificity.
  - https://github.com/zw2x/rednet_public
- ContrastQA: contrastive graph learning for protein-complex quality assessment using interface-quality labels.
  - https://doi.org/10.1002/pro.70734
- Multi-state inverse-folding/design methods already compare/use multiple conformations, including apo/holo state design.
  - Example: ABACUS-T multi-state design, https://pmc.ncbi.nlm.nih.gov/articles/PMC12630938/

### Current defensible novelty candidate

A fresh bounded search did **not** identify an exact published/public-code match for the full combination below:

> **An internal asymmetric target->binder GATv2 intervention inside frozen ESM-2, trained on same-sequence/same-mask matched correct-versus-plausible-wrong interface geometries using geometry utility defined relative to plain ESM-2, then evaluated for transfer across holo, apo, predicted, perturbed, and generated de novo geometries.**

This is a **candidate novelty claim**, not a proof of worldwide priority. Search failure cannot rule out unpublished, poorly indexed, or future work.

The project should therefore be presented as:

> We investigate whether a protein language model should *trust* a proposed target-binder geometry, not merely whether structure can be fused into a protein language model.

That framing survived the current audit more strongly than "ESM-2 + GATv2".

---

## 14. Why RFdiffusion is later, not first

RFdiffusion solves a different stage.

### RFdiffusion role

**Problem:** generate a 3-D binder backbone around/against a target.

Official repo:

https://github.com/RosettaCommons/RFdiffusion

Primary entry point:

`scripts/run_inference.py`

Model/inference internals:

`rfdiffusion/inference/model_runners.py`

### RFdiffusion input contract for our project

Conceptually:

```python
RFdiffusionInput(
    target_pdb=...,
    target_chain=...,
    design_constraints=...,
    binder_length_or_contig=...,
    optional_hotspot_constraints=...
)
```

Exact RFdiffusion configuration is kept in its own environment/config files.

### RFdiffusion output contract for our project

```python
GeneratedBackbone(
    complex_pdb_path: str,
    target_chain_id: str,
    binder_chain_id: str,
    binder_backbone_xyz: Tensor[Nb, atoms, 3],
    target_backbone_xyz: Tensor[Nt, atoms, 3],
    provenance: dict
)
```

RFdiffusion output is primarily **candidate structure/backbone geometry**. It does not replace our target-conditioned sequence-refinement model.

### Adapter boundary

Do not import RFdiffusion internals directly into `interface_esm`.

Use a small adapter module later:

```text
src/interface_esm/design/rfdiffusion.py
```

that runs an external command/environment or consumes already-produced PDB outputs and translates them into our neutral `GeneratedBackbone` structure.

Reason: RFdiffusion has heavy, version-sensitive dependencies. Keeping the integration at the file/process boundary protects the research package.

---

## 15. ProteinMPNN integration

ProteinMPNN solves the next stage:

> given a backbone, propose sequences compatible with that backbone.

Official repo:

https://github.com/dauparas/ProteinMPNN

Primary entry point:

`protein_mpnn_run.py`

Core model/utilities:

`protein_mpnn_utils.py`

### ProteinMPNN input contract for our de novo stage

From an RFdiffusion-generated complex:

```python
ProteinMPNNInput(
    complex_pdb=generated_complex_pdb,
    fixed_target_chains=[target_chain],
    designable_binder_chains=[binder_chain],
    num_sequences=N,
    sampling_temperature=T,
    optional_fixed_residues=...
)
```

For our paper, record:

- exact ProteinMPNN commit/version
- checkpoint
- designed chains
- fixed chains/residues
- sampling temperature
- number of sequences per backbone
- random seed

### ProteinMPNN output contract

Normalize external output into:

```python
SequenceCandidate(
    binder_sequence: str,          # length Nb
    per_position_log_probs: Tensor[Nb, 20] | None,
    mpnn_score: float | None,
    backbone_id: str,
    seed: int,
    metadata: dict
)
```

ProteinMPNN provides the **initial backbone-compatible binder sequence**.

CIGAT-ESM2 then asks whether the **target interface** suggests a better local sequence decision.

---

## 16. CIGAT-ESM2 in the de novo pipeline

### CIGAT input

```python
CIGATDesignInput(
    target_sequence: str,
    binder_sequence: str,              # usually ProteinMPNN initial sequence
    target_backbone: Tensor[Nt, 3 or 4, 3],
    binder_backbone: Tensor[Nb, 3 or 4, 3],
    design_mask: BoolTensor[Nb],       # usually interface positions
    geometry_source: str,              # rfdiffusion/bindcraft/etc.
    provenance: dict
)
```

### CIGAT output

```python
CIGATDesignOutput(
    amino_acid_logits: Tensor[Nb, 20],
    amino_acid_log_probs: Tensor[Nb, 20],
    geometry_utility: Tensor[Nb],
    graph_attention: optional metadata,
    proposed_substitutions: list,
    uncertainty_or_calibration: optional metadata
)
```

Important: the native residue is unknown in real de novo design, so the training-time definition of geometry utility cannot directly use a known native label at inference.

Therefore the de novo stage must use a **calibrated inference proxy** learned/validated during the benchmark rather than pretending that native-label utility is available. Candidate options must be evaluated empirically, e.g.:

- adapter-vs-base distribution shift magnitude
- calibrated geometry-reliance head
- ensemble disagreement
- external geometry confidence available at inference

Do not use ground-truth RMSD or native sequence at inference.

---

## 17. Sequence refinement loop

After ProteinMPNN:

```text
ProteinMPNN initial binder sequence
        |
        v
choose interface design positions
        |
        v
mask one or a small subset
        |
        v
CIGAT-ESM2 logits conditioned on target + geometry
        |
        v
propose top-k substitutions
        |
        v
form candidate sequences
        |
        v
independent refold / complex validation
        |
        v
keep improvements under pre-registered criteria
```

Do not mutate dozens of positions at once initially. Start with one-position or small-block proposals so attribution remains interpretable.

Planned module:

`src/interface_esm/design/sequence_refine.py`

---

## 18. Independent validation stage

The model that proposes mutations must not be the only model used to judge its own designs.

**Input**

```python
candidate binder sequence
target sequence/structure
intended complex/backbone
```

**Output examples**

```text
binder monomer confidence
complex confidence
interface confidence
backbone deviation
clash count
interface contacts / H-bonds
designability / refold consistency
runtime
```

The exact independent validator should be selected based on available compute and licensing and must be recorded before looking at final results.

Avoid training and evaluating only against the same structure predictor.

---

## 19. Complete de novo architecture

```text
TARGET PDB / structure
        |
        v
RFdiffusion / other backbone generator
        |
        |  output: candidate target+binder backbones
        v
ProteinMPNN
        |
        |  output: backbone-compatible binder sequences
        v
CIGAT-ESM2
        |
        |  target-conditioned interface amino-acid logits
        |  learned geometry-usefulness signal
        v
local interface sequence proposals
        |
        v
independent structure/complex validation
        |
        v
ranked computational designs
```

Alternative generators such as BindCraft, BoltzGen, or Proteina-Complexa are **external candidate sources**, not architectural dependencies.

This separation is useful for a paper: the same CIGAT refinement module can be tested on candidates generated by more than one upstream method.

---

## 20. Modern de novo context

The project is intentionally **not** trying to replace current large generative binder systems.

Relevant modern systems include:

- RFdiffusion - backbone generation
- BindCraft - AF2-backpropagation-based binder design pipeline
- BoltzGen - modern binder generation/ranking pipeline
- Proteina-Complexa - atomistic generative binder design with inference-time optimization

The research claim is narrower:

> Can an evolutionary sequence prior plus explicit target-interface graph reasoning improve or safely refine local sequence decisions under realistic geometry uncertainty?

That is testable without building a foundation-scale generator.

---

## 21. Implementation order from today

### Phase 1 - finish the real-complex pilot

1. PR #1 is already merged; preserve its tested core.
2. Build a small reproducible PINDER subset manifest.
3. Add batching/dataloader.
4. Lock train/val/test homology groups.
5. Add deterministic mask sampling.
6. Add minimal trainer/checkpoint/config handling.
7. Train:
   - ESM-2 baseline
   - mean
   - GAT
   - GATv2
8. Produce first held-out table.

**Stop condition:** if explicit geometry does not beat plain ESM-2 reproducibly on correct held-out geometry, debug data/representation before adding counterfactual machinery.

### Phase 2 - richer geometry

Following the revised decision, test this representation even after an inconclusive tiny CA-only pilot:

1. local N/CA/C frames
2. direction/orientation features
3. invariant tests
4. ablation against CA-RBF-only

### Phase 3 - counterfactual study

1. implement matched geometry decoys
2. implement geometry utility metric
3. implement `L_CF`
4. train ordinary GATv2 vs counterfactual GATv2
5. report clean-gain vs wrong-geometry regret

### Phase 4 - robustness

Evaluate in increasing distribution shift:

```text
holo
-> apo
-> predicted partner structure
-> held-out synthetic perturbations
-> generated backbones
```

### Phase 5 - scale

Run 8M -> 35M -> 150M; 650M only if compute permits.

### Phase 6 - external baselines

Port/execute strong baselines under controlled inputs.

### Phase 7 - de novo integration

Integrate RFdiffusion/ProteinMPNN at file/process boundaries, then perform local CIGAT interface refinement and independent validation.

---

## 22. File map - desired final repository

```text
esm2-gatv2-interface-research/
|
|-- README.md                   # short navigation only
|-- STATUS.md                   # factual current status
|-- ARCHITECTURE.md             # this file: one source of truth
|-- pyproject.toml
|
|-- src/interface_esm/
|   |-- graph.py                # existing
|   |-- adapter.py              # existing
|   |-- model.py                # existing
|   |-- objectives.py           # existing
|   |-- baselines.py            # existing
|   |
|   |-- data/
|   |   |-- alignment.py        # branch: implemented
|   |   |-- interfaces.py       # branch: implemented
|   |   |-- pinder.py           # branch: implemented
|   |   |-- splits.py           # branch: implemented
|   |   |-- dataset.py          # TODO: curated dataset/batching
|   |
|   |-- geometry/
|   |   |-- frames.py           # TODO
|   |   |-- features.py         # TODO
|   |
|   |-- counterfactual/
|   |   |-- decoys.py           # TODO
|   |   |-- matching.py         # TODO
|   |   |-- utility.py          # TODO
|   |
|   |-- training/
|   |   |-- trainer.py          # TODO
|   |   |-- checkpoint.py       # TODO
|   |   |-- config.py           # TODO
|   |
|   |-- evaluation/
|   |   |-- metrics.py          # TODO
|   |   |-- robustness.py       # TODO
|   |   |-- calibration.py      # TODO
|   |
|   |-- design/
|       |-- rfdiffusion.py       # TODO, late
|       |-- proteinmpnn.py       # TODO, late
|       |-- sequence_refine.py   # TODO, late
|       |-- validate.py          # TODO, late
|
|-- tests/
    |-- existing software tests
    |-- test_data_slice.py       # branch: implemented
    |-- future training/decoy/integration tests
```

Do not add extra planning documents for each phase.

---

## 23. Code-reading order for the student/researcher

Read the real executable path in this order. Open each module docstring first,
then a function and its test together. All paths below are under `src/interface_esm`
unless stated otherwise.

1. `data/alignment.py`: residue IDs are not tensor positions. Track missing atoms.
2. `data/pinder.py`: turn one source record and PDB pair into aligned chains.
3. `data/interfaces.py`: retain full sequence indices when filtering CA atoms.
4. `graph.py`: distances, cutoff edges and radial basis expansion.
5. `adapter.py`: receiver-wise softmax, messages, residual and zero gate.
6. `model.py`: internal layer hook, frozen parameters and live downstream gradients.
7. `objectives.py`: hide true tokens before forward; labels enter only the loss.
8. `tests/test_data_slice.py`: follow one real complex through the complete path.
9. `data/curation.py` and `data/dataset.py`: immutable manifests, split checks,
   deterministic masks and ragged batches. Explain why residues cannot be split randomly.
10. `training/trainer.py`: optimizer steps, mask-count weighting, validation-selected
    checkpoints and exact epoch-boundary resume.
11. `evaluation/metrics.py`, `runner.py`, `robustness.py`, `sources.py`: probabilities,
    family aggregation, paired intervals and source/pose caveats.
12. `geometry.py`: optional oriented features; derive why common rotation cancels.
13. Counterfactual modules: NOT IMPLEMENTED until the signal decision is satisfied.
    Study sections 7-8 first; they describe a hypothesis, not working training code.
14. `baselines.py`, `proteinmpnn.py`: interface contracts versus actually executed
    official-source models. No external score may be invented or copied from a paper.

Learning checkpoints: explain the +1 BOS offset; calculate a two-neighbor softmax
by hand; identify which parameters receive gradients at gate=0; explain why a
frozen layer still transmits derivatives; recompute one NLL from saved true log
probabilities; explain why a ranking margin does not guarantee positive utility.

## 24. The four-box rule for every module

For every file, write:

```text
INPUT
OUTPUT
MATH
WHY DOES THIS EXIST?
```

Example for `adapter.py`:

```text
INPUT
binder hidden states [Nb,D]
target hidden states [Nt,D]
edge_index [2,E]
edge features [E,R]

OUTPUT
updated binder hidden states [Nb,D]

MATH
GATv2 attention + edge-conditioned values + gated residual

WHY
let the physical target interface alter ESM-2's internal binder representation
```

Do not move on until these four answers are clear.

---

## 25. Paper-level hypothesis and success criteria

### H1 - clean geometry

Graph-conditioned ESM-2 improves held-out masked interface residue NLL/recovery over plain ESM-2.

### H2 - dynamic attention

GATv2 provides benefit over information-matched GAT or mean controls.

This may be false. If so, report it.

### H3 - counterfactual geometry

Counterfactual training improves the tradeoff:

```text
high clean-geometry gain
low wrong-geometry regret
```

compared with ordinary graph conditioning and simple geometry-noise augmentation.

### H4 - distribution shift

The advantage remains measurable on geometry sources not used to construct training negatives.

### H5 - de novo transfer

CIGAT-guided local sequence refinement improves pre-registered independent computational validation metrics on generated backbones over the initial ProteinMPNN sequence under matched compute.

Do not claim experimental binding without experiments.

---

## 26. What would make the project genuinely strong

The architecture diagram is not enough.

A strong result would include:

- family-held-out evaluation
- clean and corrupted geometry curves
- GAT vs GATv2 ablation
- multiple random seeds
- confidence intervals
- matched parameter/compute controls
- runtime and memory
- external geometry sources
- failure analysis
- generated-backbone transfer
- independent validation
- complete reproducibility manifest

The strongest interview story is:

> Existing structural protein models assume the supplied structure is useful. I tested a harder question relevant to generative design: what happens when the proposed interface itself is uncertain? I rewired explicit target-interface graph messages into ESM-2, measured their utility relative to the base sequence prior, trained on matched geometry counterfactuals, and tested whether that behavior transfers to generated binder backbones.

That is the research program this repository should now implement.

---

## 27. Final freeze rule

**Architecture v1.0 is frozen.**

Allowed experimental changes:

- ESM-2 model size
- insertion layer
- hidden width / attention heads
- masking ratio
- geometry feature richness
- decoy generation details
- loss weights

Not allowed without evidence:

- replacing ESM-2 as the central PLM
- replacing GATv2 as the primary graph hypothesis before the GAT/GATv2 test
- adding many unrelated losses/modules because a result is weak
- changing the primary metrics after seeing test results
- treating RFdiffusion/ProteinMPNN as part of the core training model
- creating duplicate planning documents

Update this file only when an experiment or verified prior art justifies a change.

## 28. Executed implementation handbook and results

This section supersedes historical status statements in older files. The
architecture above describes both executable and future stages; a file-tree
entry in section 22 is a proposed destination unless listed as implemented here.
The frozen core on original main was `9d438070901d95b5bdc970de2e2d7f797b3f8836`.
The first preserved pilot commit is `357b82e` on `research/non-de-novo-mvp`.
No direct main commit was made. PR #2 was merged externally at 7cc841c during this session (main merge 1a50696); the final results/PDF follow-up is draft PR #3.

### 28.1 Exact data and tensor contract

The model recovers native masked interface residues in existing complexes.
The target is the conditioning partner; the binder is the chain being scored.
These role names do not imply that every PINDER chain is an engineered binder.
Lengths Nt and Nb vary by example. There is one unpadded complex per forward.

| Object | Shape / type | Meaning |
|---|---|---|
| target.sequence | string of length Nt | observed canonical polymer sequence |
| binder.sequence | string of length Nb | native sequence used to construct labels |
| backbone per chain | [L,3,3] float32 | residue, atom N/CA/C, xyz in Angstroms |
| atom_mask per chain | [L,3] bool | which coordinates are observed |
| target_tokens | [1,Nt+2] int64 | BOS, target amino acids, EOS |
| binder_tokens | [1,Nb+2] int64 | BOS, visible amino acids/MASK, EOS |
| labels | [1,Nb+2] int64 | original native binder tokens, loss only |
| residue mask | [Nb] bool | which binder positions are scored |
| edge_index | [2,E] int64 | row 0 target source, row 1 binder receiver |
| edge_features | [E,16] or [E,33] | CA RBFs or RBFs plus oriented features |
| target hidden states | [Nt,320] float32 | frozen 8M representation at layer k |
| binder hidden states | [Nb,320] float32 | masked representation at layer k |
| attention/value space | [E,64] float32 | projected per-edge messages |
| scalar residual gate | [] float32 | learned tanh gate, initialized to zero |
| model logits | [1,Nb+2,33] float32 | original ESM vocabulary, not new head |
| evaluation log probabilities | [M,20] float32 | renormalized canonical amino acids |

M is the count of masked residues, not Nb. The adapter sees no native identity
for a masked binder token. It can see backbone geometry, which naturally carries
statistical information about residue identity; this is the intended structural
conditioning task. It must not see side-chain atoms encoding the hidden answer.
The target is encoded independently; a target identical to the binder could
reveal answers, so the current pilots exclude detected homologous partners.

BOS occupies token index 0. Residue index i therefore maps to token i+1.
PDB residue numbers, insertion codes and full-sequence indices are different
namespaces. `alignment.py` retains their mapping rather than assuming equality.
No SEQRES reconstruction is claimed for the observed-chain pilot.

### 28.2 Manifest and split construction

`data/curation.py` pins the PINDER development mini-index to source commit
`ebeb28a2f8411363cef722b7d293c978f7442672`; index SHA256 is
`9767a4dddf24f872a13c8241ee876e265cc45a46418709da48e7b09e49ac6d57`.
This index has 200 rows and is a development convenience sample, NOT the full
PINDER benchmark. Structures come from the official 2024-02 release. Each
manifest preserves source URLs, source hashes, original row metadata and exclusions.

The curator rejects same-UniProt partners and within-pair detected sequence
homology. Local BLOSUM62 alignment uses gap-open -10 and extension -0.5;
links require >=30% identity and >=80% aligned coverage of BOTH chains.
Transitive components join shared sequence groups, original chain/interface
clusters, PDB identifiers and source hashes. Components touching different
original splits are excluded, not reassigned to improve results.

This detects specified overlap; it does not prove absence of remote structural
homology, ESM pretraining overlap or upstream selection bias. Before publication,
use full-index sampling, scalable sequence clustering and structural-family
checks. Report rejected examples, not just the successful sample.

Manifests are written exclusively once. Canonical sorted JSON has a content
SHA256. Reading verifies both hash and split constraints before creating a
DataLoader. Checkpoints store this hash and a digest of the actual ESM tensor
bytes. Editing a manifest after training invalidates the checkpoint association.

The original locked pilot is 6 train / 5 validation / 6 test, with 72 exclusions.
Its payload hash is
`b7c51ff7c09b3deeaeb53ebc1f7307ca0574216b0701a7c39b3379304d6e13d4`.
The expanded development sample is 20 / 6 / 10 with 92 exclusions, hash
`682004be25705049d2d416b408f617915cfa807a622bf0420088ab75b9d8b20c`.
Its training examples span 9 PDBs and 14 target sequence families, so 20 complexes are not 20 independent biological families. Its test set overlaps the inspected first pilot. It is exploratory, not a fresh
confirmatory test. The same immutable expanded manifest is used by both geometry
representations; no sample is selected on its observed model score.

### 28.3 Masking and minibatches

For each native CA interface, select ceil(0.15*K) positions, at least one, from
K eligible binder residues. A local Torch generator is seeded from the SHA256
of [mask_seed, epoch, example_id]. Training changes masks by epoch; validation
and test use epoch zero. Seed 2026 controls masks independently of model seeds
7,17,27. Every attention/geometry comparison therefore hides identical residues.

`ragged_collate` returns a list, not a padded tensor. For a minibatch with B
complexes and M_b masks in item b, optimize sum_b M_b*CE_b / sum_b M_b.
Each forward/backward is sequential, with gradients accumulated before one
optimizer step. This is mathematically the masked-residue batch average; it
reduces memory without claiming parallel GPU batching. A final short batch
uses its own denominator. No graph edge ever crosses examples.

### 28.4 Internal intervention and gradients

The frozen 8M ESM has six Transformer layers, width 320, and 33 vocabulary
entries. Intervene after layer 3. Independently encode the target through the
same layer under no_grad; take residue states, excluding boundary tokens.
Run the masked binder through the original ESM with a temporary layer hook;
replace only binder residue states by the adapter result. Preserve BOS/EOS.
The hook is removed even if a forward raises, preventing accidental later hooks.

For each edge j->i, q_i=Wq*h_i, k_j=Wk*t_j and e_ji=We*r_ji.
GATv2 score is a^T LeakyReLU(q_i+k_j+e_ji). The GAT comparator places
LeakyReLU after scalar projection. Mean uses uniform incoming-edge weights.
Normalize scores independently for each receiver i, then aggregate
m_i=sum_j alpha_ji*(Wv*t_j+Wedgevalue*r_ji).
The update is h'_i=h_i+tanh(g)*Wo*m_i. Isolated residues receive exactly zero.

Edge-conditioned values matter: with only one neighbor, softmax equals one,
so distance supplied only to attention scores cannot affect that message.
All three variants use the same value construction. Mean has unused score
parameters in the reference module; results report active and allocated counts.

Frozen parameters have requires_grad=False; that does NOT imply wrapping all
later ESM layers in no_grad. Their operations must retain derivatives with
respect to the changed hidden states. Otherwise the adapter cannot learn.
At g=0, tanh(g)=0: base logits are reproduced exactly. The first update can
change g while message weights initially get zero loss gradient. Never also
zero the output projection, which would block that first gate gradient.

### 28.5 Training and checkpoint contract

`TrainConfig` is a frozen dataclass. Defaults are 8M, layer 3, hidden width 64,
AdamW learning rate 0.001, weight decay 0.01, gradient clipping 1.0, batch size
2, mask fraction 0.15, cutoff 8 Angstroms and CPU. Model seeds are independent
of masks. Python, NumPy and Torch are seeded; deterministic Torch algorithms
are requested. Exact equality is tested for epoch-boundary CPU resume, not
promised across hardware, PyTorch versions or future stochastic transforms.

Only adapter parameters enter AdamW. Each epoch selects its score on validation
family-mean canonical-20 NLL. `best.pt` stores the selected adapter and config;
`last.pt` also stores optimizer state, epoch/history, RNG state and best adapter
so far. Frozen upstream weights remain in the ESM cache. Resume rejects changed
manifest, backbone or config (except an increased epoch budget). It restores
Torch/Python state; current training has no NumPy random draws after initialization.

Training CE uses the original 33-token vocabulary. Evaluation renormalizes
canonical-20 logits to support comparisons with external models. These are
explicitly different denominators; do not compare the training loss column
numerically with the evaluation NLL as though they were identical objectives.

### 28.6 Evaluation definitions and uncertainty

At a masked position with true residue a, NLL=-log p(a), perplexity=exp(mean NLL).
Top-1 and Top-5 check whether a appears in the highest one/five probabilities.
Perplexity is conditional masked-token perplexity, not an autoregressive whole
sequence likelihood. More accurate native recovery does not directly measure affinity.

Metrics are stored per example, then averaged within a target sequence family
and across families. Residue-micro metrics are separately available. Paired
comparisons require identical example IDs, masks and family labels. Delta NLL
is model minus plain ESM: negative is better, utility is its negative. The
95% interval resamples family-level paired deltas 2,000 times with seed 2026.
Six or ten families yield very uncertain intervals; residues are not independent
replicates. Seed summaries average metrics, not logits or model ensembles.
They report variability across training seeds separately from family intervals.

The first pilot used 3 epochs: just 9 optimizer steps per run on six training
complexes. Each of mean/GAT/GATv2 ran at seeds 7,17,27. All checkpoints and
configurations are preserved in `results/pilot_checkpoints/`.

| Original pilot model | Family NLL | Top-1 | Top-5 |
|---|---:|---:|---:|
| Plain ESM2-8M | 2.908962 | 0.083333 | 0.458333 |
| Mean, three-seed average | 2.908982 | 0.083333 | 0.458333 |
| GAT, three-seed average | 2.908981 | 0.083333 | 0.458333 |
| GATv2, three-seed average | 2.908981 | 0.083333 | 0.458333 |
| Official CA-ProteinMPNN | 1.641375 | 0.597222 | 0.826389 |

GATv2 mean delta NLL is +0.000019405; family-bootstrap 95% interval is
[-0.000063367,+0.000117819]. Top-1/Top-5 are unchanged. There is no demonstrated
improvement. This is an underpowered precursor experiment, not a test of the
counterfactual objective, and not proof the broader hypothesis is false.

### 28.7 What the external baseline actually does

`proteinmpnn.py` runs real official CA-ProteinMPNN source pinned to commit
`8907e6671bfbfc92303b5f79c4b5e6ce47cdef57`, with `v_48_020.pt`.
Read [the original repository](https://github.com/dauparas/ProteinMPNN) and its
`protein_mpnn_utils.py` before interpreting this wrapper. It does not train a
replacement network or fabricate a published benchmark result.

Concatenate target and binder CA coordinates into X [1,Nt+Nb,3]; valid CA mask
is [1,Nt+Nb]. Chain encodings are 1 and 2, and binder residue_idx receives an
offset of 200. Sequence S [1,Nt+Nb] uses ProteinMPNN's alphabet of 20 amino
acids plus X. ALL queried native binder labels are replaced by X before inference.
For each queried residue, decoding order puts visible residues first, then that
query, then other hidden residues. Take that query's 20 normalized amino-acid
probabilities. The test changes hidden native labels and checks predictions
remain identical. This costs one official forward per queried position.

ProteinMPNN sees intrachain and cross-chain structure, richer information than
CIGAT's interface graph. The above is a task-level comparison, not an equal-input
architecture ablation. Training overlap with these PDBs is not excluded. This is
CA-only scoring, not full-backbone ProteinMPNN, not a complete sequence likelihood,
and not the later sequence-generation stage. ESMC and LM-Design/ByProt have not
been executed. Their interface stubs are not measured baselines. The PST-like
comparator in the reference repo is educational, not a faithful PST reproduction.

### 28.8 Robustness that was really executed

Controlled binder translations of 0.5,2,5 Angstroms rebuild graphs while keeping
native masks and sequences fixed. They test sensitivity, not realistic negative
pose discrimination. Easy disconnected or clashing graphs are not matched decoys.

`evaluation/sources.py` also evaluates available apo/predicted monomers after
sequence alignment and proper Kabsch superposition into the native pose. It
rejects ambiguous alignments, low coverage/identity and degenerate fits. Source
hashes, alignment coverage, fitted RMSD and exclusions are recorded. Missing
alternate partners may explicitly retain a holo partner, producing a labeled
hybrid. This native-assisted experiment tests conformational source shift;
it is NOT blind docking or prospective robustness on unknown interfaces.
The original pilot retained 3 apo/hybrid and 3 predicted cases, excluding 3 per source. All per-seed scores and exclusions are in `geometry_sources.json`.

### 28.9 What could be distinctive, and what is not

A frozen PLM, structural adapter, invariant frame, GATv2, residual gate or
contrastive loss alone is not a defensible novelty claim. Read
[the current audit](docs/NOVELTY_AUDIT.md) for primary sources and limits.
LM-Design, PST, MULAN, SPURS, SurfDesign and EvoStruct are close structural
conditioning precedents. [LOGICA](https://arxiv.org/abs/2606.18703) uses gated
context adapters with native token heads and contrastive logit-space learning.
[Refold](https://arxiv.org/abs/2603.14350) gates unreliable structural priors.
RedNet, ContrastQA and other decoy/quality work further narrow the claim.

The candidate contribution is an empirical formulation: hold target sequence,
binder sequence and hidden residue fixed; vary ONLY plausible matched interface
geometry; ask whether internal asymmetric graph messages provide positive
native-residue utility and discriminate correct from matched wrong geometry,
including source shifts. No exact full match was verified in our bounded audit.
That is uncertainty, not proof of priority. A reviewer can still find earlier
work, or judge the combination insufficiently important without strong experiments.

Crucially, U(G+)-U(G-)=log p_theta(a|G+)-log p_theta(a|G-): the base ESM term
CANCELS. Subtracting the baseline does not invent a new ranking loss. A model
can improve that margin while BOTH geometries hurt base ESM. Report absolute
U(G+), U(G-), paired discrimination and wrong-geometry harm, not just margin.
The current global scalar gate cannot conditionally switch off bad individual
geometries. A reliability claim would require separately tested behavior.

### 28.10 Conditional counterfactual implementation contract

This describes unimplemented work, not executed code or tested novelty. Proceed
only after the strengthened base demonstrates credible held-out geometry use.

A future decoy record must store parent example hash, seed, rigid binder transform,
unchanged sequence/mask hashes, source split, native/decoy contact counts, degree
profiles, CA clash proxies, interface size and pose-quality label. Generate
candidates without using residue-recovery scores. Match nuisance statistics
within predefined tolerances; reject near-native positives mislabeled negative,
severe clashes, empty interfaces and failed matches. Report rejection rate and
remaining matching imbalance. CA clashes are only proxies; use proper structural
quality checks for publication. Never relabel an unmatched pose as a valid negative.

A paired batch carries one Sample and G+/G- graphs for the SAME token tensors.
Compute three forwards (base under no_grad, positive and negative with gradients),
gather identical true labels, and calculate U per masked residue. Optimize
L=CE(G+)+lambda*mean(relu(margin-Uplus+Uminus)). Tune margin/lambda on validation
only; compare ordinary MLM against this objective with the same training budget.
Unit tests must cover baseline cancellation, gradient direction, pair identity,
matching tolerances, invariance, forbidden train/test parent overlap and zero gate.
Do not claim this future loss has been tested because the underlying model tests pass.

### 28.11 Compute and reproducibility

Observed host: Windows, Python 3.12.14, PyTorch 2.14 CPU, fair-esm 2.0.0,
about 7.52 GiB physical RAM; CUDA unavailable in installed Torch. The first nine
training runs took 110.39 seconds summed, including loading and validation but
excluding downloads. Maximum sampled CIGAT test-process RSS was 385,519,616 bytes
(about 368 MiB). This is NOT training peak memory or a general minimum requirement.
RSS is sampled every 10 ms and can miss peaks; CUDA peak allocation is null here.
Concurrent new experiments invalidate timing comparisons with the original serial pilot.

Approximate float32 weight storage alone is 4 bytes times parameter count:
8M about 32 MB, 35M about 140 MB, 150M about 600 MB. Total memory is larger:
activations, optimizer state, graph edges, attention matrices and framework caches
also occupy memory. Frozen downstream layers still retain adapter gradients.
Attention scales quadratically with sequence length. No 35M/150M training run
has been executed. GPU/RAM capacity must be profiled at actual sequence lengths;
8-16 GB GPU and 16 GB host RAM are untested planning estimates, not measured needs
or a purchase recommendation. Full de novo generation has separate requirements.

Install from `pyproject.toml` with `python -m pip install -e ".[test,research,pdf]"`.
The research extras include BioPython, PyArrow, NumPy and psutil. PDF extras use
ReportLab and pypdf. Avoid mixing a newer ESMC distribution into the same Python
namespace without checking compatibility; use a separate environment if necessary.

```text
python -m interface_esm.data.curation --cache runs/pinder-expanded --output NEW_MANIFEST.json --per-split 20 --max-length 512
python -m interface_esm.experiments --manifest results/expanded_manifest.json --output NEW_RUN --epochs 15 --seeds 7 17 27 --geometry frames
python -m pytest -q
```

Use a NEW output path; manifests and run directories reject accidental overwrite.
Set RUN_PRETRAINED=1 and RUN_REAL_DATA=1 to enable original integration tests;
PROTEINMPNN_DIR points to separately downloaded pinned official source/weights.
The exact executed commands and test counts belong in `docs/VALIDATION.md`.

### 28.12 Future RFdiffusion boundary: documented, not implemented

The later pipeline is target structure -> RFdiffusion binder backbone ->
ProteinMPNN initial binder sequence -> CIGAT interface refinement -> independent
refolding/interface validation. No RFdiffusion generation has been run here.
Read [RFdiffusion](https://github.com/RosettaCommons/RFdiffusion), including
`scripts/run_inference.py`, its configuration examples and checkpoint instructions.
We would invoke its official program in its own environment rather than copy
its neural network into `model.py`. Input is a target PDB with an explicit chain,
residue/hotspot mapping, length/contig constraints, checkpoint and seed. Output
is a designed complex backbone PDB plus retained target/binder mapping and metadata.
Do not infer chain identity merely from output chain order.

Next invoke official full-backbone ProteinMPNN with target sequence fixed and
binder positions designable. Input is the complex N/CA/C/O backbone, chain map,
fixed-position constraints, temperature and seed. Output is initial binder FASTA
and score metadata. These become CIGAT's visible/masked tokens; the backbone
stays fixed while local amino-acid proposals change. Feed each proposal to an
independent refolding/complex validator. Record seeds and provenance at every
boundary; do not treat native-assisted alignment as independent validation.

For a generated candidate, the true amino acid is unknown. Native-residue utility
used in this paper's recovery experiment is therefore unavailable as ground truth.
Candidate likelihood differences can rank proposals but require independent
validation; optimizing one's own model score alone invites self-confirming errors.
Tubulin/longevity remains optional future work, never the primary proof.

### 28.13 Completion ledger and what remains

This ledger retains the original 20 equally weighted work packages. DONE means
implemented and verified within the stated development scope, not that a full
research claim is settled. PARTIAL means useful working coverage with material
limits. It is not an estimate of time, effort or publication readiness.

| Work package | Status | Evidence / remaining limit |
|---|---|---|
| 1 Internal frozen ESM intervention | DONE | reference core and pretrained tests |
| 2 Invariant graph and adapter controls | DONE | mean/GAT/GATv2, zero gate |
| 3 Masked-residue objective | DONE | hidden tokens excluded from input |
| 4 Real-complex data path | DONE | official PINDER integration |
| 5 Software verification | DONE | 36 executed tests |
| 6 Dataset and leakage-safe splitting | PARTIAL | bounded checks; full structural audit missing |
| 7 External baseline interfaces | PARTIAL | CA-MPNN connected; ESMC/LM-Design absent |
| 8 Canonical architecture | DONE | this specification and reading order |
| 9 Current novelty audit | DONE | bounded search; priority not proved |
| 10 Batching/dataloading | DONE | deterministic ragged microbatches |
| 11 Training/checkpoints | DONE | exact CPU epoch-boundary resume tested |
| 12 Evaluation | DONE | family/micro metrics, paired intervals, timing/RSS |
| 13 Identical-example experiments | DONE | measured development pilots |
| 14 Multiple training seeds | DONE | 7,17,27; limited uncertainty precision |
| 15 Geometry-source robustness | PARTIAL | native-assisted CA sources, no blind poses |
| 16 Local-frame geometry | DONE | optional 33-feature path and invariance test |
| 17 Matched plausible decoys | NOT STARTED | conditional on credible geometry signal |
| 18 Counterfactual training | NOT STARTED | main hypothesis still untested |
| 19 Serious external comparisons | PARTIAL | official CA-MPNN only |
| 20 Architecture PDF | DONE | rendered from this canonical specification |

Thus 14/20 DONE (70%), 4/20 PARTIAL (20%), 2/20 NOT STARTED (10%) by work-package
count. The missing counterfactual study is scientifically central; 70% does not
mean 70% of a publishable paper. De novo generation is deliberately outside this
non-de-novo ledger and remains unimplemented.

The next scientific work is obtaining a substantially larger and more diverse
leakage-controlled training cohort, diagnosing generalization and confirming
that correct interface geometry helps on genuinely untouched families. If that
fails, investigate whether cross-interface-only information is sufficient and
compare against simpler conditioning controls before extending the claim.
If it succeeds, implement the decoy/utility contract in 28.10 and evaluate both
clean recovery and wrong-geometry harm. Neither an unlimited coding model nor
more documentation can replace these experiments.

### 28.14 Expanded experiment: actual measured result

Both geometries ran 15 epochs (150 optimizer steps per run), three attention variants and seeds 7,17,27: 18 additional runs. Epoch selection used validation only. The test table averages metrics across seeds, not a prediction ensemble. All evaluated test masks match exactly; there are 10 target families and 40 masked residues.

| Geometry / model | NLL | Top-1 | Top-5 | Delta NLL vs ESM | 95% family interval |
|---|---:|---:|---:|---:|---|
| Plain ESM2-8M | 2.887138 | 0.083333 | 0.458333 | 0 | reference |
| ca / mean | 2.889885 | 0.080556 | 0.452778 | +0.0027469 | [-0.0139162, +0.0206568] |
| ca / gat | 2.891976 | 0.080556 | 0.452778 | +0.0048377 | [-0.0122908, +0.0232712] |
| ca / gatv2 | 2.887593 | 0.083333 | 0.469444 | +0.0004547 | [-0.0003744, +0.0011905] |
| frames / mean | 2.887202 | 0.083333 | 0.458333 | +0.0000640 | [-0.0001121, +0.0002427] |
| frames / gat | 2.887205 | 0.083333 | 0.458333 | +0.0000660 | [-0.0001114, +0.0002453] |
| frames / gatv2 | 2.887203 | 0.083333 | 0.458333 | +0.0000647 | [-0.0001135, +0.0002439] |
| Official CA-ProteinMPNN | 1.888560 | 0.475000 | 0.862500 | task-level baseline | richer conditioning |

No model demonstrates a test NLL gain. CA GATv2's small Top-5 increase is not
accompanied by improved NLL or Top-1 and is insufficient evidence of superiority.
Frame GATv2 validation delta NLL is +0.000173834, with family interval
[+0.000061419,+0.000299401], i.e. a small worsening on this development set.
All frame runs selected epoch one; extending training produced overfitting rather
than an established benefit. These results do not test the proposed paired
counterfactual objective, which is still absent. They also do not establish that
a different data scale or optimization setup cannot work.

The planned prerequisite for counterfactual learning is not satisfied. Do not
advertise the candidate-novel stage as implemented, trained or validated. The
valuable deliverable now is a reproducible negative result and a working research
platform, not a successful new design method. Preserve both pilots before any
future revised training or data-selection decision.

Files: `results/expanded-ca_results.json`, `results/expanded-frames_results.json`,
matching `results/expanded-*_checkpoints/`, and `results/expanded_diagnostics.json`.
Diagnostics found 10/40 test masks with only one incoming target neighbor; their
attention weight is necessarily one. The mean incoming degree over test masks is
2.775. Edge-conditioned values still use geometry there, but a single-neighbor
case cannot demonstrate an advantage from dynamic neighbor ranking.
