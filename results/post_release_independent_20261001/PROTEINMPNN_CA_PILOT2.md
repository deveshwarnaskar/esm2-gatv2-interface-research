# Official CA-ProteinMPNN smoke test (two exposed post-release families)

[Run 37211606207](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/37211606207) completed, with official commit `8907e6671bfbfc92303b5f79c4b5e6ce47cdef57` and CA `v_48_020.pt` checkpoint SHA256 `f28f40170e21858c5ff31ef50b6e63414ff76dc331b19f85aa8586a12031744a`. The [raw JSON](proteinmpnn_ca_pilot2.json) retains all 20-AA log distributions on four fixed positions. GitHub artifact digest SHA256 `fc65ebe9c259cdf7b4197da886267cfabe7b82e48be06e44d50136617fa2be21`.

The first attempt [37211486112](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/37211486112) stopped before model scoring because a manifest cluster label was incorrectly compared to the archived diagnostic-family label. The corrected check uses the manifest's `provenance.diagnostic_component`, and the completed smoke test verifies chain ordering and masks.

| Example | Fixed positions | Binder-only NLL | Complex NLL |
|---|---:|---:|---:|
| rcsb_10VB | 15, 39 | 0.193267 | 0.147570 |
| rcsb_12NP | 2, 94 | 2.461435 | 1.360018 |

The two-family mean complex-minus-binder NLL is -0.573557. The software's bootstrap interval from just two families is not interpretable evidence of population benefit; this is a smoke test. Conditional ProteinMPNN sees other native binder residues, and neither arm measures binding. The 64-family descriptive run follows the locked protocol. The original final holdout and historically exposed validation remain untouched.
