# Post-run physical-control audit — Dockground CA-ProteinMPNN pilot — 2026-10-04

Status: **important limitation; preserve the pilot, do not overinterpret it.** This audit was performed after the frozen eight-complex run and therefore cannot retroactively change its protocol.

## Why this audit was necessary

The frozen selection required every wrong pose `G-` to have minimum inter-chain heavy-atom distance at least 1.5 Å, but did not impose the same raw-coordinate heavy-atom threshold on Dockground model 1 (`G+`). Dockground Set 2 uses unbound component structures and distributes unrefined docking poses, so a near-native pose can contain side-chain clashes even when its backbone-level placement is credible.

For the eight scored complexes, raw minimum inter-chain heavy-atom distances were:

| complex | G+ min heavy Å | selected G- min heavy Å | G+ min CA Å | G- min CA Å |
|---|---:|---:|---:|---:|
| 4pj2 | 0.648 | 1.850 | 3.305 | 2.747 |
| 1wrd | 1.146 | 1.604 | 2.965 | 3.487 |
| 1ycs | 0.771 | 1.611 | 4.770 | 4.801 |
| 4gmj | 0.774 | 1.580 | 2.969 | 4.863 |
| 4j4l | 0.372 | 1.505 | 4.085 | 4.379 |
| 1jk9 | 0.354 | 1.788 | 2.975 | 3.672 |
| 2a5d | 0.596 | 1.783 | 3.542 | 4.098 |
| 3f1p | 0.327 | 1.857 | 3.885 | 5.212 |

Thus all eight `G+` raw poses fail the 1.5 Å all-heavy threshold that was imposed on `G-`.

## What this does and does not invalidate

CA-ProteinMPNN only receives C-alpha geometry in this pilot, so the side-chain heavy-atom clashes are **not direct model inputs**. The C-alpha minimum distances remain in a plausible non-overlapping range, and `G+` is externally designated as the near-native Dockground pose. Therefore the run still has value as a controlled **CA-geometry baseline pilot**.

However, the raw all-atom plausibility criterion was asymmetric. For that reason this eight-complex result is not sufficient to certify the final "physically matched native-versus-wrong pose" control required for a novelty claim. In particular, its negative `Delta_pose` direction must not be interpreted as proof that ProteinMPNN lacks correct-pose information in general.

The exact contacted residue identities also differ substantially between G+ and selected G- (as expected for genuinely wrong poses); matching only global interface counts does not make the local contact topology identical. That is the intended intervention, but it leaves decoy-source/topology shortcuts to be tested before scaling.

## Required follow-up

1. Preserve the frozen eight-complex result unchanged.
2. Treat its decision as `NO_BASELINE_COLLISION_ESTABLISHED_IN_PILOT`, not as evidence of successor novelty.
3. Add a label-blind sensitivity in which physical treatment of G+ and G- is symmetric: preferably uniform backbone/side-chain relaxation or an externally curated benchmark whose near-native and wrong poses are both physically prepared. If a CA-only baseline is retained, predeclare backbone/CA plausibility criteria symmetrically rather than using a side-chain criterion only on G-.
4. Run at least one stronger established inverse-folding comparator under the same A/B/C intervention before claim freeze.
5. Do not expand successor training or touch the original final holdout until those controls are resolved.
