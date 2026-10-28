# Begin at zero: GitHub and code navigation for the V65–V74 antibody sequence-recovery project

**Audience:** a beginner who has never written a Python machine-learning model.  
**Last checked:** 28 October 2026.  
**This document is a reading/navigation map, not a runnable installation guide.** Start with [the current V65–V74 research index](V65_V74_RESEARCH_INDEX_20261028.md). The older V49 RA-SACT project in root README and older `src/interface_esm/` experiments are *different tracks*.

## Step 0 — Understand GitHub before opening Python

- A **repository** ("repo") is a folder of code and research files whose revisions are recorded.
- A **branch** is a separate line of changes. Our latest V65–V74 ancestry is on branch `research/v74-validation-only-component-ablation-20261028`, not necessarily on `main`. In the GitHub website, use the branch dropdown above the files to choose that exact branch.
- A **commit** is a saved snapshot of changes (latest index checkpoint `2ee1e4d` at this document's drafting). A **pull request (PR)** proposes changes; **PRs #26–#35 remain drafts**. Do not assume unmerged experiments appear on GitHub's default `main` view.
- A **path** such as `scripts/v70_family_holdout_20261028.py` means: open the `scripts` folder, then click this file. GitHub shows line numbers. Clicking the three dots or pressing the `y` key may produce a link pinned to a specific commit.
- File types: `.md` is readable Markdown; `.py` is Python; `.ipynb` is a Jupyter/Kaggle notebook; `.json` is structured experiment output; `.pt` is a saved PyTorch data/model checkpoint, **not** Python source code; `.csv` is tabular metadata; `.cif` stores structural coordinates.
- **Read**, don't run code yet. Some training scripts require private data and pinned pretrained libraries that are **not fully available from GitHub alone**.

## Step 1 — Open the two short orientation documents

1. [Root README](../README.md). It documents **V49 RA-SACT** (a *different* research task). The note near the top links back to V65–V74.
2. [V65–V74 research index](V65_V74_RESEARCH_INDEX_20261028.md). Read sections **Exact problem and model inputs**, **Performance**, and **What has not been proven**. This is your high-level map.

**At this step, know the task:** given a known native antibody–antigen complex backbone and antigen sequence, predict the **antibody's hidden amino acids**. This is **native sequence recovery**, *not* a demonstration of physically generating/validating a binder.

## Step 2 — Learn six Python reading concepts (no need to write code yet)

- `import torch` loads a library installed outside our repo; `torch` is PyTorch.
- `from torch import nn` brings in neural-network building blocks such as `nn.Linear`.
- `def load_pretrained(...):` declares a **function** (a callable sequence of instructions).
- `class GraphESM(nn.Module):` declares a **class** defining a trainable PyTorch model. `__init__` creates its layers; `forward` defines what happens when data passes through them.
- `model(row, features, device)` implicitly calls `model.forward(...)`.
- `requires_grad_(False)` freezes weights; `loss.backward()` computes gradients; `optimizer.step()` updates **only trainable parameters**.

You will also encounter a **tensor** (a numeric array), a **checkpoint** (`.pt` saved model weights), an **epoch** (one pass through the training examples) and a **logit** (an unnormalized score for an amino-acid choice).

## Step 3 — Find where the example's protein data comes from

**Open:** [`scripts/v65_preprocess_split_20261027.py`](../scripts/v65_preprocess_split_20261027.py).

Important reading order (approximate line numbers):

1. Lines 1–16: `ROOT`, `DEST`, `FOLDER`; one source folder is FIT training, another is separate VALIDATION. No publisher final TEST selection.
2. `chain_atoms` (around line 18): extracts the four backbone atoms **N, Cα, C, O** and the amino-acid sequence from a structure chain.
3. `parse_agchains` (around line 30): determines which structure chains are antigen.
4. `main` (around line 40): loads metadata and structures; produces a dictionary for each complex.
5. Around lines 80–100: `contact_mask` denotes binder positions within **10 Å Cα** of antigen; `edge_index` contains antigen→binder graph edges within **12 Å Cα**.

A single `row` dictionary has keys: `id`, `family`, `target_coords`, `binder_coords`, `target_seq`, `binder_seq`, `contact_mask`, `edge_index`, `target_n`, `binder_n`. **The true `binder_seq` is for supervised training loss or post-hoc evaluation only, never for the model prediction input.**

**Imports:** Python's `argparse, csv, json, pathlib, time, re, collections, math`; external `torch` and Biopython classes `Bio.PDB.MMCIFParser` and `Bio.SeqUtils.seq1`. It does **not** import another V65 Python file. It writes data `fit_fouratom.pt` or `validation_fouratom.pt` to separate experiment folders; those private data assets are not GitHub tutorial examples.

## Step 4 — Open THE core training and architecture file

**Open:** [`scripts/v65_train_replicates_fit_only_20261027.py`](../scripts/v65_train_replicates_fit_only_20261027.py). Read **this one before any V66–V74 experiment**. It contains the complete core modeling logic. It is not just an import or wrapper.

Read these sections **in this order**, using GitHub's line numbers:

| Approximate line | Name | What it does |
|---|---|---|
| 1–15 | imports, `AA`, `CMLM_AA`, `set_seed` | Maps 20 amino acids to numerical classes; seeds randomness |
| 16 | `load_pretrained` | Loads **frozen ESM-2 t6-8M** and **frozen pretrained ProteinMPNN-CMLM encoder/decoder** |
| 44 | `cache_cmlm` | Uses known structure and antigen sequence to compute initial antibody score probabilities and frozen structural node embeddings; binder prediction tokens hidden |
| 80 | `class CrossGraph` | Optional antigen→binder **mean aggregation** or **GATv2-style attention**; accepts graph edges and coordinates |
| 114 | `class GraphESM` | Builds the full trainable correction model around the frozen foundation models |
| ~125–165 | `GraphESM.forward` | Combines CMLM scores and frozen structural embeddings, graph context, predicted binder sequence, injected ESM-2 context and final correction logits |
| 168 | `loss_for` | Compares predicted amino-acid scores with native binder sequence during FIT training; contact residues weighted 3× |
| 181 | `run_replicates` | Trains the matched no-graph, mean-graph and GATv2 variants under the frozen seed protocol, saving checkpoints and logs |

**CRUCIAL: where does `ESM-2` come from?** Inside `load_pretrained`, this file imports `esm` and invokes `esm.pretrained.load_model_and_alphabet_local`. ESM-2's transformer implementation is from the **external ESM package** and its pretrained `.pt` weight file, **not a Python class we wrote inside this repository**.

**And ProteinMPNN-CMLM?** `from byprot.encoder import MPNNEncoder` and `from byprot.decoder import MPNNSequenceDecoder` come from a **pinned external ByProt/LM-Design-style library copy under the runtime's pretrained assets**, loaded at runtime by `sys.path.insert(...)`. The checkpoint `proteinmpnn_cmlm.ckpt` contains its pretrained weights. These are not Python scripts magically imported from `src/interface_esm/`.

The class `CrossGraph` is our **custom** GATv2-style implementation, not an import of `torch_geometric.nn.GATv2Conv`.

### Sketch of the core flow

```text
Known antigen sequence + known antigen/binder 4-atom backbone
      |
      v
Frozen ProteinMPNN-CMLM encoder + decoder
      |             \
      |              \--> initial 20-AA binder logits ("prior")
      v
Frozen antigen and binder structural node embeddings
      |
      +--> CrossGraph(mode="gatv2"/"mean"/"no_graph")
      |          |
      +----------+--> trainable structural/graph injection
      |
CMLM-predicted binder sequence (NOT native binder labels)
      |
      v
Frozen ESM-2 8M, with trained structural injection after layer 1
      |
      v
Trainable correction head --> correction logits
      |
CMLM initial logits + trainable scaled correction --> final 20-AA logits
      |
      v
FIT-only loss or evaluation-only accuracy
```

### What the file imports/depends on

```text
scripts/v65_train_replicates_fit_only_20261027.py
 ├─ Python standard library: os, sys, random, time, json, math, pathlib, hashlib, zipfile, argparse
 ├─ NumPy: numpy
 ├─ PyTorch: torch, torch.nn, torch.nn.functional
 ├─ external ESM package: esm + esm2_t6_8M_UR50D.pt
 ├─ external ByProt: byprot.encoder.MPNNEncoder + byprot.decoder.MPNNSequenceDecoder
 ├─ trusted pretrained checkpoint: proteinmpnn_cmlm.ckpt
 └─ training-only private .pt dataset: fit_fouratom.pt
```

No direct `from src.interface_esm... ` import in the V65 core script. It defines its own `CrossGraph` and `GraphESM` classes.

## Step 5 — Understand why direct GATv2 failed, and how code evolved

Do **not** open every file in `scripts/`. These are **deliberate independent experiments**, not 20 modules all automatically loaded together.

Read in chronological order:

| File | What changed |
|---|---|
| [`scripts/v66_train_fit_only_20261027.py`](../scripts/v66_train_fit_only_20261027.py) | `CrossGraph` explicitly zeros graph messages at binder residues with no antigen neighbors; same basic `GraphESM` |
| [`scripts/v68_train_fit_only_20261028.py`](../scripts/v68_train_fit_only_20261028.py) | Changes edge-direction geometry from global XYZ to **binder-local N–Cα–C frame**, to make graph output rotation-consistent |
| [`scripts/v69_train_fit_only_20261028.py`](../scripts/v69_train_fit_only_20261028.py) | Adds `class SignedGatedResidual` (around line 197), trained on top of an **already frozen trained no-graph** model; results failed the improvement gate |
| [`scripts/v70_family_holdout_20261028.py`](../scripts/v70_family_holdout_20261028.py) | Trains new no-graph and GATv2 models **separately**, while excluding a whole family group; tests fixed positive vs reverse graph-logit differences |
| [`scripts/v71_family_C_training_20261028.py`](../scripts/v71_family_C_training_20261028.py) | Extends the same training pattern to new family holdout C; despite filename, its driver function remains named `run_v70` because it was copied/adapted |
| [`scripts/v73_family_D_train_20261028.py`](../scripts/v73_family_D_train_20261028.py) | Trains matched models for previously untested family holdout D; same inherited driver name `run_v70` |

**Important import detail:** Each `*_train_fit_only*` / `v70_family_holdout*` / `v71_family_C_training*` / `v73_family_D_train*` above **re-declares its own model classes** rather than importing the previous version. That creates duplication, but also preserves the exact historical model implementation for every experiment. A change to V73 does not automatically alter V70 or V65.

The earlier negative checks are available under [`results/v65_20261027/`](../results/v65_20261027/) through [`results/v70_20261028/`](../results/v70_20261028/). Do not skip them if you're explaining *why* the final recipe was invented.

## Step 6 — Find the exact winning rule (read these two files carefully)

**File A:** [`scripts/v71_family_ensemble_evaluator_20261028.py`](../scripts/v71_family_ensemble_evaluator_20261028.py).

- Around the beginning: `import v70_family_holdout as mod`. **This import name refers to an external experiment-staged copy of the V70 model definition**, not a matching module filename in the GitHub `scripts/` folder. The equivalent source to read is `scripts/v70_family_holdout_20261028.py`.
- Around lines 75–100: look for `B11`, `B23`, `G11`, `G23`. They are logits produced by *four trained models*.
- The code constructs `pure=(B11+B23)/2`, `gat=(G11+G23)/2`, then `disagreement=(B11.argmax(-1)!=B23.argmax(-1))`.
- The winning formula is under the dictionary key `"disagreement_graph_25pct"`: **`pure + 0.25 * disagreement * (gat-pure)`**.
- Lower in the file, it computes per-complex held-out accuracy and compares all preregistered recipes. This V71 stage was used to **select** that rule; do not count it as pristine confirmation.

**File B:** [`scripts/v72_frozen_recipe_validation_20261028.py`](../scripts/v72_frozen_recipe_validation_20261028.py).

- Look around lines 75–110 for `B11`, `B23`, `G11`, `G23` and **the same formula** as above.
- Loads four-seed no-graph checkpoints (as an extra comparison), but the **selected graph ensemble uses 2 no-graph + 2 GATv2 models**.
- `bootstrap` computes a **descriptive** uncertainty interval.
- Around `main`, the code asserts that the evaluation folder contains **no FIT or TEST input**. It uses the previously consulted separate 128-complex development VALIDATION only and never calls an optimizer.
- **Runtime dependency:** `import v72_model_definition as v` is a temporary alias in the isolated evaluation directory (built from the earlier trained model implementation). This `v72_model_definition.py` alias is **not a separately tracked GitHub file**. To read the class source it represents, open `scripts/v70_family_holdout_20261028.py` and `scripts/v68_train_fit_only_20261028.py`. This is a **reproducibility-packaging gap**, not a new secret model.

**File C:** [`scripts/v73_frozen_family_D_evaluator_20261028.py`](../scripts/v73_frozen_family_D_evaluator_20261028.py). This applies the same **already fixed** rule to previously held-out group D. Read its result in [`results/v73_20261028/V73_OUTCOME.md`](../results/v73_20261028/V73_OUTCOME.md). You can then read [`scripts/v73_crossfit_robustness_20261028.py`](../scripts/v73_crossfit_robustness_20261028.py) to see how all 935 out-of-fold predictions were aggregated.

## Step 7 — Look at the CMLM and ESM-2 component comparison

**Open:** [`scripts/v74_component_evaluator_20261028.py`](../scripts/v74_component_evaluator_20261028.py).

- Its `main` loads **only** the validation structures and frozen pretrained checkpoint files.
- It calculates a CMLM-only 20-AA score, an all-masked standalone ESM-2 score, and an ESM-2 masked-position score with CMLM guesses as context.
- It computes the **fixed** 50/50 fusion; no optimizer or gradient updates. The standalone all-mask ESM-2 reference is deliberately weak because it has no target/structural context.
- Read the complete table at [`results/v74_20261028/V74_FULL_COMPONENT_ACCURACY_REPORT.md`](../results/v74_20261028/V74_FULL_COMPONENT_ACCURACY_REPORT.md).
- The evaluator imports `v65_model_reference`, another **staged alias** whose corresponding Python source is the V65 training/replication model. This short name does not exist as a directly tracked `v65_model_reference.py` on the branch.
- The companion [`scripts/v74_archive_component_report_20261028.py`](../scripts/v74_archive_component_report_20261028.py) **does not train or predict**; it combines already saved JSON reports.

## Step 8 — Recognize files you do *not* need to study initially

- [`ARCHITECTURE.md`](../ARCHITECTURE.md) is very long and records many **historical** research architectures, not a single up-to-date implementation of V72.
- `src/interface_esm/` is an earlier Python package for the broader research lineage. **The V65–V74 core training scripts do not import it.** Reading it first will mislead you about the latest model.
- `scripts/v1...` through `scripts/v63...` and earlier `results/` describe prior research/experiments; not random junk, but **not the first reading route**.
- The `.ipynb` files under [`notebooks/`](../notebooks/) are exact archival Kaggle notebook sources. They commonly **embed copies of the full training code** plus dataset-mount checks; they do not necessarily `import` their corresponding `scripts/vXX...` file.
- `tests/` contains regression/smoke tests; for example [`tests/test_v68_local_frame_20261028.py`](../tests/test_v68_local_frame_20261028.py) verifies geometry properties, and [`tests/test_v73_family_D_20261028.py`](../tests/test_v73_family_D_20261028.py) verifies the new family isolation. The tests may rely on external local private fixture paths; they are not a public tutorial launcher.
- Big `.pt` files under `results/` are evidence/checkpoints; they are not scripts. Do not edit or replace historical results.

## Actual Python import/dependency map: don't confuse copies with modules

```text
DATA PREPARATION
  scripts/v65_preprocess_split_20261027.py
    -> standard Python + torch + Bio.PDB / Bio.SeqUtils
    -> outputs isolated fit_fouratom.pt / validation_fouratom.pt

MODEL IMPLEMENTATION / TRAINING
  scripts/v65_train_replicates_fit_only_20261027.py
    -> standard Python + numpy + torch
    -> external esm package + external byprot.encoder, byprot.decoder
    -> private pretrained checkpoints + FIT data
    -> defines CrossGraph, GraphESM, loss_for, run_replicates internally

  scripts/v66_train_fit_only_20261027.py
  scripts/v68_train_fit_only_20261028.py
  scripts/v69_train_fit_only_20261028.py
  scripts/v70_family_holdout_20261028.py
  scripts/v71_family_C_training_20261028.py
  scripts/v73_family_D_train_20261028.py
    -> each has copied/modified self-contained classes and same core external imports
    -> each is a separate historical training experiment; not direct imports of each other

COMPARISON / EVALUATION
  scripts/v71_family_ensemble_evaluator_20261028.py
    -> staged alias "v70_family_holdout"
    -> SOURCE EQUIVALENT: scripts/v70_family_holdout_20261028.py
    -> pretrained assets + FIT-family-heldout trained checkpoint weights

  scripts/v72_frozen_recipe_validation_20261028.py
    -> staged alias "v72_model_definition"
    -> SOURCE EQUIVALENT: local-frame GraphESM from V68/V70
    -> pretrained assets + saved checkpoint weights + isolated 128 VALIDATION structures

  scripts/v73_frozen_family_D_evaluator_20261028.py
    -> staged alias "v70_family_holdout"
    -> FIT-family-D heldout checkpoints and metrics only

  scripts/v74_component_evaluator_20261028.py
    -> staged alias "v65_model_reference"
    -> SOURCE EQUIVALENT: V65 replication code
    -> pretrained assets + isolated 128 VALIDATION structures

  scripts/v73_crossfit_robustness_20261028.py
    -> Python standard-library only; reads per-complex JSON results, not model files
```

### Are there miscellaneous/duplicated files?

**Yes.** The repo is an **experiment archive**, not a polished Python package:

1. `scripts/v65_train_fit_only.py` and `scripts/v65_train_fit_only_20261027.py` (plus the separately frozen replicated version) preserve close historical variants. They should **not be casually deleted**, because they may differ and support specific checkpoints.
2. Repeated `CrossGraph`/`GraphESM` definitions across scripts are real duplication. It is deliberate for reproducible historical runs, but it is **not ideal teaching or software maintenance design**.
3. Several validation scripts rely on external **staged module aliases** and private data/assets; they are not directly executable from GitHub checkout without environment reconstruction.
4. The repository currently has many separate tracks (V49 assay study, earlier PINDER graph diagnosis, V65–V74 inverse folding). Their source files are not all part of a single shared runnable architecture.

**We should not refactor these exact archived experiment files destructively.** A clean future release should add a small separate `inverse_folding/` package with uniquely named modules and explicit dependencies, parity tests against frozen old checkpoints, an environment lockfile and public/authorized data loaders. That work has not been done yet.

## Very short reading checklist

- [ ] Select GitHub branch `research/v74-validation-only-component-ablation-20261028`.
- [ ] Read [V65–V74 index](V65_V74_RESEARCH_INDEX_20261028.md).
- [ ] Read [data preprocessing](../scripts/v65_preprocess_split_20261027.py).
- [ ] Read **every line** of [the V65 core model](../scripts/v65_train_replicates_fit_only_20261027.py).
- [ ] Compare V66 and V68 `CrossGraph` methods, then V69 `SignedGatedResidual`.
- [ ] Read V70's `run_v70` and its family splits.
- [ ] Read V71's `disagreement_graph_25pct`, then V72's frozen evaluator.
- [ ] Read V73's independent family-D evaluator and the four-fold robustness report.
- [ ] Read V74's frozen-only component evaluator and 17-configuration results table.
- [ ] Only after this, explore archived prior art, external pretrained ESM/ByProt source classes and the older `src/interface_esm/` package.

**When reading code, ask for each line:** What values enter this function? Which model weights can change? Does this read `binder_seq` as an input or only as a scoring label? Does this process use FIT, inner holdout, development VALIDATION or the sealed publisher TEST? Which `.pt` checkpoint produced this result?
