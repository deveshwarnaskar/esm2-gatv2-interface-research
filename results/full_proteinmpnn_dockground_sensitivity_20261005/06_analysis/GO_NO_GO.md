# Dockground full-backbone ProteinMPNN v_48_020 intervention pilot — GO/NO-GO

Status: **NO_BASELINE_COLLISION_ESTABLISHED_IN_PILOT**

This decision concerns one established inverse-folding baseline under the frozen matched-pose endpoint. It is **not a novelty decision** and is not evidence of affinity or experimental binder success.

- Complexes scored: 8 (predeclared target 8)
- Across-complex mean `Delta_pose`: -0.257271
- Median `Delta_pose`: -0.192110
- Positive-complex fraction: 0.250
- Deterministic complex-bootstrap 95% interval: [-0.488014, -0.033998]
- Collision gate: bootstrap 95% lower bound > 0 and at least 75% of complex-level mean Delta_pose values > 0
- Collision gate met: **false**
- Input analysis CSV SHA256: `d1a699c53b4782197a6ee66cac7c4bc8ac71934665dfc7777d625ea758504da5`

## Interpretation rule

A positive lower confidence bound together with >=75% positive complexes is treated as a **baseline collision signal**: full-backbone ProteinMPNN v_48_020 already expresses the controlled correct-pose contribution strongly enough that the successor claim must be weakened or reformulated before training.

If that gate is not met, the result means only that this pilot did **not establish** the effect in full-backbone ProteinMPNN v_48_020. It does not prove the effect is absent in ProteinMPNN, other inverse-folding systems, LOGICA/RedNet-like methods, or larger cohorts. The exact-mechanism literature audit and other matched baselines remain required.

The original reserved final holdout remains outside this pilot and must not be scored for architecture selection.
