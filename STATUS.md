# What is actually finished?

The canonical, detailed status and code-reading order are in [ARCHITECTURE.md](ARCHITECTURE.md), section 28. Current development is on `research/non-de-novo-mvp`, draft PR #3. PR #2 was merged externally during the session; no direct main commits were made.

Implemented: frozen internal ESM-2 intervention, asymmetric mean/GAT/GATv2, zero gate, real PINDER alignment/interface path, deterministic manifests/masking, ragged batches, trainer, adapter/optimizer checkpoints, evaluation, and optional invariant N/CA/C geometry.

Executed: the original 6/5/6 three-seed pilot; official CA-ProteinMPNN scoring; controlled translations and available native-assisted apo/predicted source tests. The 20/6/10 expanded CA-versus-local-frame experiment also completed: 18 runs, no demonstrated NLL improvement. See canonical section 28.14 for all metrics.

The original GATv2 pilot did not improve ESM-2 detectably. Software correctness is not evidence of better binding. Matched plausible decoys and counterfactual training are not yet implemented or experimentally tested. ESMC/LM-Design and larger ESM sizes have not been run. RFdiffusion/de novo is documented only.

No first-ever or publication-ready claim is supported. Historical planning documents are background; the canonical architecture supersedes their status estimates.
