# V19 Hodge JUN gate — exact runtime optimization — 2026-10-10

**Status: implementation-only change before any gate metric was observed. Scientific protocol unchanged.**

The first execution reached only fold-start progress messages and was terminated before a result artifact or any evaluation metric was printed. The Hodge pair network was spending most runtime materializing the concatenated `[context, source-aa, destination-aa]` tensor for all 400 amino-acid pairs.

For the existing linear layer `h([z,e_a,e_b])`, the preactivation is exactly `W_z z + W_a e_a + W_b e_b + bias`. The implementation now computes those three linear terms separately and broadcasts their sum before applying the same `tanh` and output layer. This is algebraically the identical network with identical parameters, loss, gradients, data, folds, seed, epochs and thresholds; it only avoids a much larger temporary concatenation.

CPU thread count is raised from 1 to 4 for execution speed. Thread count is not a model or optimization hyperparameter and does not change the frozen statistical decision rule.
