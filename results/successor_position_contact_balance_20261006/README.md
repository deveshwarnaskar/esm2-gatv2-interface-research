# Frozen V0 positionwise contact balance — 6 October 2026

## Scope and reproducibility

This score-blind, post-cache audit reads only the frozen 27-complex Dockground successor cache (20 train complexes from 20 families, seven development complexes from six families), SHA256 `d08c3581d77b43112a81336027aeb6acc17f868e2342394a88f54a798525ff17`. No original validation or final holdout data were scored. Run:

```bash
python scripts/audit_successor_position_contact_balance.py results/successor_pilot_cache_20261005/cache.json > /tmp/position_balance_audit.json
```

The script checks the cache hash, frozen split membership, coordinate finiteness, design-position and target mappings. At each frozen binder design position, it counts target C-alpha atoms within 8 Å under the native and wrong poses. The descriptive "balanced" column means *both* poses have at least one contact and the wrong/native contact count ratio is in [0.5, 2]. This ratio was inspected after the pose controls were frozen; it is **not a preregistered selection criterion** and must not be used to select a favorable V0 subset.

| Geometry measure | Train (20 complexes) | Development (7 complexes) | Total |
|---|---:|---:|---:|
| Frozen binder design positions | 325 | 122 | 447 |
| Positions with wrong-pose target contact | 41 | 13 | 54 |
| Positions with target contact in both poses | 41 | 13 | 54 |
| Positions with 0.5–2× CA contact count | 20 | 7 | 27 |
| Entire complexes retaining contact at every design position | 0 | 0 | 0 |
| Native CA contact edges | 953 | 399 | 1352 |
| Wrong-pose CA contact edges | 159 | 39 | 198 |

All 54 retained-contact positions change target-residue contact sets, and all 27 roughly balanced positions do so. These are **post-hoc geometric descriptions**, not evidence that the wrong poses are contact matched at the complex level. The previously documented result that 393/447 positions have zero wrong-pose contact remains the primary failure.

## Decision

The frozen V0 pose pairs do not test residue-level target-interface utility in a generally contact-retaining competing pose. No complex passes even the minimal all-design-position contact-retention criterion. The dataset may serve as a null/dissociation diagnostic, including its negative evidence, but training on the 27 roughly balanced positions would create a post-hoc selected benchmark. Do not present a positive likelihood ranking here as a novel pose-aware sequence design result.

For a **new independent cohort**, freeze a positionwise target-contact coverage and balance rule, complete-atom physical checks, matching and tie-breaking *before* model scores. Source-supplied CAPRI decoys are generic protein interfaces; separately obtain real binder–antigen complexes for binder-specific claims. Family/domain screening must cover both chains, and a distinct prospectively held-out source or family cohort must confirm any method claim. Contrast native masked NLL with sequence-level designability and selectivity checks; it is not binding success.

Full per-complex counts and frozen design-position indices: [audit.json](audit.json). This is a descriptive gate only; it never changes the frozen 20/7 split or PR #5/#6 results.
