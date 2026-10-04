# Hosted full-backbone ProteinMPNN matched-pose sensitivity — 2026-10-05

Status: **NO_BASELINE_COLLISION_ESTABLISHED_IN_PILOT**. This is preserved negative/limiting evidence, not a novelty claim.

GitHub Actions run `37231871419` completed successfully from pre-score commit `7b3bb74cd4fe415f44fdea6fc40bcaacea3cf3bd`. The workflow first froze the score-blind eight-complex cohort under the predeclared symmetric N/CA/C/O plausibility rule, then downloaded the pinned official full-backbone ProteinMPNN v_48_020 checkpoint and scored the frozen manifest.

## Frozen inputs and provenance

- Dockground archive SHA256: `aae9fcd72a6b27b907dca630d148e68622bceef1154326acdc1535bd4596087d`.
- Frozen 20-row queue SHA256: `054987188f5fa52f6df4f82a6b6530ee85c2d0c7999d5433f4562164a130f8f5`.
- Paired-pose manifest SHA256: `48f263a8f8bfd6faab7a91acdd236184e1b2d44e2900a3b8afd10d2485a74bcd`.
- Protocol SHA256: `1cea13b44934661de0c6aaefcf35ee2e00078690cef9006d575b8a6253954477`.
- Official ProteinMPNN source SHA256: `74c8f9b7553422a7a0bbd705874844ee103c8926c2c96f154a87e0b824071e1b`.
- Full-backbone v_48_020 checkpoint SHA256: `c9cb4a671d79604111231f8dbfc7c590e06f1197453b7a6854ac6661a642f5bd`.
- Analysis CSV SHA256: `d1a699c53b4782197a6ee66cac7c4bc8ac71934665dfc7777d625ea758504da5`.
- Hosted artifact ZIP digest reported by GitHub: `sha256:db7d8218c6548d5f235fd9d30cf10004a4ba11ee57aebf86af06784cbfb2a0e2`.

Selected queue ranks were 1, 2, 3, 4, 6, 8, 9, 10: `4pj2`, `1wrd`, `1ycs`, `4gmj`, `4j4l`, `2a5d`, `3f1p`, `2gwf`. Rank 5 failed the original wrong-pose geometry gates and rank 7 failed the new symmetric N/CA/C/O minimum-distance gate before model construction.

## Predeclared result

Across the eight complex-level mean `Delta_pose` values:

- mean: `-0.2572709988`;
- median: `-0.1921097487`;
- positive-complex fraction: `0.25` (2/8);
- deterministic 20,000-draw complex-bootstrap 95% interval: `[-0.4880139008, -0.0339978980]`;
- collision gate: **false**.

The two positive complex means were `1wrd` (`+0.073711`) and `2gwf` (`+0.179218`). The remaining six were negative. These numbers are sequence-likelihood intervention statistics, not affinity, docking success, or experimental binder performance.

## Interpretation

The result does not establish that full ProteinMPNN lacks target-pose information. It establishes only that this predeclared eight-complex sensitivity did not show the robust positive correct-pose contribution required for the project's baseline-collision warning. Together with the preserved CA-ProteinMPNN pilot, this weakens the immediate collision concern that ordinary ProteinMPNN already solves the exact controlled endpoint.

It still does **not** establish successor novelty. Dockground Set 2 uses unrefined component poses. This sensitivity made the N/CA/C/O geometry seen by the full model symmetric at the 1.5 Angstrom minimum-distance level, but it did not symmetrically relax all atoms or establish physical binding energetics. The candidate claim must therefore remain about a controlled sequence-design contribution of supplied backbone-level interface geometry unless stronger physical controls are obtained.

The original PR #5 validation and final holdout were not used. No successor-training result is contained here.
