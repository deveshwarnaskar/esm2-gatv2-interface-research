# CIGAT-ESM2 Research Architecture v1.0

> **Canonical architecture document.**
>
> This file is the single source of truth for the research architecture. Do not create additional "final plan", "v2 architecture", or duplicate roadmap documents. If the architecture changes because an experiment falsifies an assumption, update this file and record the reason in git history.
>
> **Status on 2026-09-21:** reference model + real-complex vertical slice exist; real held-out training, counterfactual geometry training, strong external baselines, and de novo integration remain to be implemented.

---

## 1. Project in one sentence

**CIGAT-ESM2 (Counterfactual Interface Graph-Attention Adaptation of ESM-2)** asks whether explicit target-binder 3-D interface geometry should be allowed to change ESM-2's amino-acid predictions, and trains the model to benefit from correct geometry more than from carefully matched plausible-but-wrong geometry.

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

### 4.2 Real-data branch

Branch: `research/real-data-slice`

Draft PR: **#1 - Add real PINDER complex path through unchanged CIGAT-ESM2**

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

The branch currently records a real opt-in PINDER fixture test using official ESM-2 8M. The PR reports:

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

## 5. Current completion estimate

These percentages describe the project as of the branch above.

| Area | State | Rough completion |
|---|---|---:|
| Core ESM-2 internal intervention | DONE | 95% |
| GAT/GATv2/mean reference adapter | DONE | 90% |
| CA-distance graph + invariance tests | DONE for MVP | 85% |
| Masked-residue objective | DONE | 90% |
| Software/unit validation | DONE for MVP | 90% |
| Real PDB/PINDER parsing/alignment slice | PARTIAL but working | 65% |
| Leakage checks/split validation | PARTIAL | 50% |
| Dataset curation for training | NOT STARTED | 10% |
| Batching/dataloader | NOT STARTED | 0% |
| Real training loop/checkpoints/configs | NOT STARTED | 5% |
| Held-out real-complex benchmark | NOT STARTED | 0% |
| Rich local-frame geometry | NOT STARTED | 0% |
| Counterfactual matched-decoy generator | NOT STARTED | 0% |
| Geometry-utility loss/metrics | NOT STARTED | 0% |
| Holo/apo/predicted robustness benchmark | NOT STARTED | 0% |
| Strong external baseline runners | NOT STARTED | 10% scaffold only |
| ESM-2 35M/150M/650M scaling | NOT STARTED | 0% |
| RFdiffusion integration | NOT STARTED | 0% |
| ProteinMPNN runner integration | NOT STARTED | 0% |
| CIGAT sequence-refinement loop | NOT STARTED | 0% |
| Independent de novo validation | NOT STARTED | 0% |
| Tubulin/longevity case study | NOT STARTED | 0% |

**Software MVP:** roughly 70-80% complete.

**Full scientific project:** roughly 25-30% complete.

The next bottleneck is evidence, not another neural-network block.

---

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

## 9. Richer geometry - after the MVP signal exists

Current RBF distance features are deliberately minimal.

Final edge features should be tested incrementally:

```text
RBF(CA distance)
+ local target-to-binder direction
+ relative local-frame orientation
+ edge-type indicators
+ missing-frame mask
```

Construct local residue frames from N, CA, C so the representation remains invariant to global rigid-body rotation/translation.

Do not feed raw global XYZ coordinates into vanilla GATv2 and claim invariance.

Planned modules:

```text
src/interface_esm/geometry/
    frames.py
    features.py
```

Richer geometry is an ablation/representation improvement, not the novelty headline.

---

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

1. Review and merge/fix PR #1 only after tests are understood.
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

Only if Phase 1 works:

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

Learn from local project code first.

### 1. `graph.py`

Be able to answer:

- What is a node?
- What is an edge?
- Why is edge direction target -> binder?
- What does `torch.cdist` produce?
- What is an RBF?
- Why is global rotation/translation irrelevant?

Only then inspect ProteinMPNN geometry features as reference:

https://github.com/dauparas/ProteinMPNN/blob/main/protein_mpnn_utils.py

### 2. `adapter.py`

Be able to answer:

- What are query/key/value in this graph setting?
- Which dimension is `Nb`, `Nt`, `D`, `E`, `R`?
- Over which neighbors is softmax normalized?
- Why can GATv2 be query-dependent?
- What does the residual gate do?

Then read:

https://arxiv.org/abs/2105.14491

### 3. `model.py`

Be able to draw:

```text
tokens -> embeddings -> Transformer layers -> LM head
```

and mark exactly where the graph intervention happens.

Then read, in this order:

1. https://github.com/facebookresearch/esm/blob/main/esm/model/esm2.py
2. https://github.com/facebookresearch/esm/blob/main/esm/modules.py
3. https://github.com/facebookresearch/esm/blob/main/esm/multihead_attention.py

### 4. `objectives.py`

Be able to explain:

- why labels are masked before encoding
- what cross-entropy is
- why masked NLL is not binding energy

### 5. Tests

Read:

- `tests/test_model.py`
- `tests/test_attention.py`
- `tests/test_graph_and_baselines.py`
- `tests/test_data_slice.py`

Before running each test, predict why it should pass.

### 6. New data slice

Read:

```text
data/alignment.py
data/pinder.py
data/interfaces.py
data/splits.py
```

### 7. Trainer

Only after understanding one real example end-to-end.

### 8. Counterfactual decoys

Only after clean-geometry training is real.

### 9. RFdiffusion / ProteinMPNN integration

Only after the core model has a result worth transferring.

---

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
