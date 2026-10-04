# TICKET BASELINE-INTERVENTION-001

## Purpose

Build the Week-1 kill-test harness for an existing strong inverse-folding baseline before implementing the successor model.

## Scientific question

For the same target, same binder backbone, same binder sequence labels and same design mask:

- binder-only condition;
- native target pose `G+`;
- physically plausible wrong pose `G-`;

does an existing complex inverse-folding model already produce a robust residue-level target-pose marginal sequence effect?

## Initial implementation target

Reuse `src/interface_esm/proteinmpnn.py` and official CA-ProteinMPNN infrastructure already present in the repository.

The new harness must expose three conditions without changing model weights:

### A. binder-only

Only the binder backbone and visible binder sequence context are available. No target coordinates, target sequence, target chain labels or target-derived features may enter the model.

### B. native complex

Current matched target + binder geometry.

### C. wrong-pose complex

Exact same target and binder labels/masks, with only the target-binder relative pose changed according to a prevalidated pose manifest.

## Output

Per example and queried binder residue:

- native amino-acid index;
- `log_p_base_native`;
- `log_p_native_pose_native`;
- `log_p_wrong_pose_native`;
- `delta_plus`;
- `delta_minus`;
- `delta_pose = delta_plus - delta_minus`;
- example/family identifiers;
- residue index;
- pose IDs/hashes;
- model/checkpoint/source hashes;
- manifest/config/git SHA.

No aggregate scientific claim should be embedded in the runner.

## Required tests

- binder-only output invariant to arbitrary changes in target coordinates/sequence because target data are absent;
- native/wrong runs use identical design positions and hidden-token treatment;
- target/binder labels cannot be swapped silently;
- deterministic repeated run;
- malformed/missing pose provenance fails loudly;
- no queried binder position lacks required coordinates;
- existing ProteinMPNN baseline behavior remains unchanged when invoking the legacy path.

## Prohibited

- selecting decoys by ProteinMPNN score;
- modifying the sealed final holdout;
- changing model weights;
- training a new architecture;
- changing the predeclared design mask to improve results;
- calling this behavior novel.

## Acceptance

Primary agent reviews the diff and hand-checks one example before any large run.
