# V19 direct target-coupling gate — memory-safe implementation note — 2026-10-10

**Status: implementation-only correction before any completed fit. Novelty claim: NONE. Frozen scientific protocol unchanged.**

The first full run reached `fold 0 start` but the host had only about 0.5 GB free physical RAM and WSL terminated with `Wsl/Service/E_UNEXPECTED` before a fold result or model-selection metric was produced. This is a systems failure, not an experimental result.

For the mutation-effect objective, `EnergyModel.delta(x,w,m)` previously materialized all 20 amino-acid energies and then gathered the WT and mutant coordinates. The other 18 coordinates do not enter the loss or gradient for that mutation. The implementation now evaluates only the same shared energy function at `w` and `m` and returns `E(m)-E(w)`. This is algebraically identical for the frozen objective and does not change parameters, architecture, data, split, optimizer, effective batch size, epochs, seed, loss, thresholds, or controls.

Embedding arrays are also materialized from the NPZ archive once before use; this avoids repeated decompression and does not change any numeric values.

No assay outcome from the V19 direct gate was inspected before these implementation changes; no result file was produced by the crashed attempts.
