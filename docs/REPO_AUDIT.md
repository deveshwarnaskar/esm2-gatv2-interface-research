> Historical background: current implementation status, reading order and decisions are maintained in [the canonical architecture](../ARCHITECTURE.md). Earlier status estimates here are superseded.

# Repository audit and preservation record

## Standalone repository migration

The research code was copied from source commit
`947046b58fd16af1859474c1ddb7caa943d11546` into the new private repository
`deveshwarnaskar/esm2-gatv2-interface-research` at the user's request. The new
layout is `src/interface_esm/`, `tests/`, `docs/`, README and STATUS. No numbered
tutorial, old sample data, setup script or old project plan was copied. Packaging
paths were updated and tests rerun. No new architecture extension was silently
introduced by this migration. New research decisions are explicitly proposals.

The record below describes the **original** repository audit, not files present
in this new repository. A final live check found that the user's account had
already merged original PR #1 on 2026-09-20 at 20:08:43 UTC, before this migration
turn. Original main is therefore `b50cbc84ba74219e1f205da7dcf436199f89b815`, not
`df71234a`. This migration did not perform or reverse that merge. Older tutorial
files themselves were preserved; the old repository also contains the earlier
research additions. Continue research in this standalone repository.

Audited 2026-09-21. Repository: `deveshwarnaskar/esm2-gatv2-proj`.
Starting commit: `df71234a2c619394232922c614522e65553bf9e0` (main).
Research branch: `research/cross-interface-esm2`.

## Existing material

| Files | Observed purpose | Research limitation |
|---|---|---|
| `src/00_check_env.py`, `setup.sh` | Environment setup / inspection | No isolated research dependency specification |
| `src/01_esm2_embedding.py` | Frozen per-residue sequence embeddings | Downstream consumers do not alter ESM-2's logits |
| `src/02_embedding_explorer.py` | Inspect/plot embeddings | Educational analysis |
| `src/03_protein_graph.py` | PDB C-alpha or sequence-window graph | Sequence fallback is not interface geometry; chain/sequence alignment needs explicit validation |
| `src/04_gatv2_model.py` | Downstream GATv2 and hand-worked toy | Training labels are residue-index parity, not biological targets |
| `main.py`, `src/README.md` | Tutorial entry points | Preserved existing run path |
| `docs/00*`, `docs/01*`, `docs/04*`, `docs/05*` | Beginner and project notes | Historical claims require independent checking |
| `docs/02_SIDE_PROJECT.md`, `side-projects/` | Tubulin/longevity interests | Optional case study, not evidence for primary model |
| `data/graphs/*.csv` | Small sample graph | Not a train/validation/test dataset |

All tracked pre-existing files are retained without edits, moves or renames.
The new package is under `src/interface_esm/`. New root documents govern
the research track. Synced ChatGPT `sources/` files outside this checkout remain
read-only and are not copied into the Git repository.

## Corrections to carry forward

The old toy compares different neighbor sets; that alone does not demonstrate
query-dependent ranking over a common neighbor set. Our research tests include
a controlled GAT/GATv2 ranking example. An architectural expressivity result is
not evidence that GATv2 will improve this biological task.

ESM-2 is a sequence language model; ESMFold adds a separate structure prediction
system. Embeddings, logits, predicted folding quality and measured binding are
different objects. Combining embeddings and geometry does not guarantee better
predictions, publication, internship selection or competition performance.

## Conversation continuity

The full available text of **Protein Project Plan** was retrieved, including the
transition from downstream ranking/repair ideas to an internal interface adapter.
The final request takes precedence over abandoned TRIAGE-Bind/CounterBind variants.
The archived conversation's attachment contents were not needed to define this
scaffold; prior assistant citations and claims were independently checked where
used. The two supplied paper PDFs remain preserved in the project mirror.

## Preservation check

After implementation, `git diff --name-status df71234a` must list only additions.
No result from the parity tutorial is included in the new research evidence.
