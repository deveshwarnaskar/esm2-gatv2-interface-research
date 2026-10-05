# Two further all-atom Train docking pilots: 1/60 fixed-gate poses

[Hosted matrix run 37205381307](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/37205381307) applied the same pinned 10-swarm × 30-glowworm × 20-step LightDock fastdfire budget, experimental all-atom source verification, native interface restraints, seed 49317 and strict physical/Cα gates to the remaining full-400 alias-unblocked atom-viable Train pairs. The two complete pose/source/ranking archives and audits are committed below; reconstruct each ZIP by concatenating its `zip.part*` files in lexical order and check the SHA256.

| Pair | Qualified | Main failures | Complete ZIP SHA256 | Audit SHA256 |
|---|---:|---|---|---|
| 6RIE | **1/30** | 29 heavy clashes | `fa1c0ec8a0568108a70f60d71088b86b678bbc3c6269e7f9309eaf7ec5f3170f` | `a77896a4d67fc71fc7f92db547249b34fcd5cc7a73355b7b980d4a53f83f9f94` |
| 7OBR | **0/30** | 25 heavy clashes; five heavy-contact imbalance | `ede8fad38b75ca739949fc2103fd824bfc8451fbd3a46a551f82288287add8df` | `379ae157dd1456a1d5ac10cbe5a20d6214ab193e499b94d1efdbbbc64324eabd` |

The 6RIE passing `lightdock_3.pdb` has 2.243 Å minimum interchain heavy distance, 92/116 = 0.793 native heavy-contact ratio, 18 decoy Cα edges, 4.372 Å minimum Cα distance, 8.483 Å binder-interface RMSD from native and contact Jaccard 0.267; its two fixed masked positions remain contacted with mean degree error 0.5. The target aligns to ~0.0000076 Å. The source and generated chains have complete backbone and median eight heavy atoms per residue. This is a **physically plausible wrong-pose control on one Train family**, not evidence that any model distinguishes target pose. The 2FYL pilot remains 0/30, giving **1/90 across three families**. This is far below the frozen coverage gates. No model NLL has been scored on the passing pose; no threshold was changed; all failed candidates remain archived. The original validation and final holdout remain untouched.
