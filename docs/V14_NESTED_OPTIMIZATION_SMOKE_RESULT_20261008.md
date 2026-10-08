# V14 nested optimization smoke result — 2026-10-08

**Status: `DO_NOT_ESCALATE_UNDER_FROZEN_RULE`. V14 empirical promotion: FAILED. Novelty claim: NONE. Original validation/final holdout: SEALED.**

The frozen V14 smoke used only the newly component-separated 234/58 split derived from the diagnosis **train** partition. Parent validation/test records were excluded and the original final holdout was not scored.

## Matched result

Frozen ESM-2 family-macro NLL: **2.8895528795**.

After exactly one epoch:

- standard GATv2 adapter NLL: **2.8887078649**;
- V14 triadic-logit adapter NLL: **2.8895528844**;
- V14 minus standard: **+0.0008450195**.

The first frozen condition (`<= +0.02`) passes.

Registration utility (`rolled NLL - actual NLL`):

- standard: **+0.0000258498**;
- V14: **+0.0000000203**;
- V14 minus standard: **-0.0000258295**.

The second frozen condition required V14 minus standard registration utility `>= +0.005`; V14 fails decisively and moves in the wrong direction.

Training NLLs were 2.7530673508 (standard) and 2.7533602607 (V14). Neither arm had a structurally zero-gradient sample. Final gates were 0.0232410 (standard) and 0.00690853 (V14), so the V14 gate did move from zero but the direct purified registration branch produced essentially no development registration utility.

## Decision

Do **not** escalate V14 to a larger multi-seed comparison under this learning recipe. Do not tune the width, seed, threshold, mask rule, epoch count, or registration transform after seeing the result.

The result suggests that the very strong pure candidate-AA x target-feature x geometry restriction is trainable at the gate level but does not expose useful registration signal on this cheap reconstruction screen. This is evidence against V14 as the paper's leading architecture under the frozen recipe; it is not proof that the mathematical composition is historically non-original or universally useless.

V12 and V13 remain rejected for their independent reasons. PR #5/#6 and all previous negative checkpoints remain untouched. Original validation and final holdout remain sealed.
