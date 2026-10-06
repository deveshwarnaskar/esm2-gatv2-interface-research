# AbBiBench 5A12 exact sequence overlap: negative

Frozen [inventory rule](../../docs/ABBIBENCH_5A12_PAIR_INVENTORY_FREEZE_20261007.md), [Actions run 37529537392](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/37529537392), artifact ID 11443812162, ZIP SHA-256 `cf88cd980fc4928110ac5057d5a586f8c7fb0eb6dec791675de0241cf04dfa6b`; full [machine result](aggregate.json). Official AbBiBench revision `7d9c73e23c3c535fbb73ef073cf2fb9633e1fda8`.

The published ProteinMPNN score tables contain 944 unique `5a12_ang2` heavy/light sequences and 29,981 unique `5a12_vegf` sequences. **Zero exact (heavy chain, light chain) pairs overlap**. Source binding scores and model likelihoods were not analyzed. Raw table SHA-256s and byte counts are in the machine result.

This is a precise source-coverage failure for a paired same-binder target effect in those two *particular released score tables*. It does not say 5A12 dual-target variants were never assayed in the original papers; nor does it negate their published target-specific optimization. It means the AbBiBench tables cannot simply be joined into the controlled 5A12 mutation × target contrast or be reported as a matched baseline. The original validation and final holdout remain untouched; no architecture novelty follows.
