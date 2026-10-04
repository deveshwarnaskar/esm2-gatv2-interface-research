# Dockground CA-ProteinMPNN intervention pilot — GO/NO-GO

Status: **NO_BASELINE_COLLISION_ESTABLISHED_IN_PILOT**

This decision concerns one established inverse-folding baseline under the frozen matched-pose endpoint. It is **not a novelty decision** and is not evidence of affinity or experimental binder success.

- Complexes scored: 8 (predeclared target 8)
- Across-complex mean `Delta_pose`: -0.218441
- Median `Delta_pose`: -0.127690
- Positive-complex fraction: 0.250
- Deterministic complex-bootstrap 95% interval: [-0.440068, -0.043551]
- Collision gate: bootstrap 95% lower bound > 0 and at least 75% of complex-level mean Delta_pose values > 0
- Collision gate met: **false**
- Input analysis CSV SHA256: `f88833b273d8ece2069c0eca56d122035dca66ed6264e079d31021d563e07cd1`

## Interpretation rule

A positive lower confidence bound together with >=75% positive complexes is treated as a **baseline collision signal**: standard CA-ProteinMPNN already expresses the controlled correct-pose contribution strongly enough that the successor claim must be weakened or reformulated before training.

If that gate is not met, the result means only that this pilot did **not establish** the effect in CA-ProteinMPNN. It does not prove the effect is absent in ProteinMPNN, other inverse-folding systems, LOGICA/RedNet-like methods, or larger cohorts. The exact-mechanism literature audit and other matched baselines remain required.

The original reserved final holdout remains outside this pilot and must not be scored for architecture selection.
