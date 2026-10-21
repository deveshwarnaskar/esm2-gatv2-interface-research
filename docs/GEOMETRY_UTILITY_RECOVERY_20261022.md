# CIGAT-ESM2 geometry-utility recovery — 22 October 2026

## Decision and objective

**Actual work performed:** returned to the **original trained ESM-2 + target/binder 3D graph GATv2 adapter**. Implemented and trained a *new exploratory geometry-registration branch*, not another partner-graph / V49-only prototype. Ran 5 software tests, real-complex geometric registration diagnostics on three previously trained GATv2 checkpoints, new pilot training on three random seeds, and new-branch ablations.

**Scientific verdict:** NO independently validated architecture gain. The experiments give an actionable diagnosis: on an already scored historical five-complex pilot validation set, the trained old adapter barely responds to a degree/feature-multiset-preserving reassignment of edge features, and a simple separately gated registration contrast also fails to produce convincing improvement. The **existing larger original Gate C** already rejected the standard adapter; we did not reopen its final holdout.

Everything below is **nonpublication pilot/development evidence**. No claim that this creates better de novo binders, increases stability, improves docking quality, or provides novelty.

## Why investigate geometry specifically?

The frozen Gate C on 292 train / 58 validation / 58 sealed final examples had 18 replications and did not pass the registered family-bootstrap gate. Although some models had numerically lower validation masked-residue NLL, confidence intervals included zero. Original [`results/diagnosis_stage_c_20260929_446644d3018d/decision.json`](../results/diagnosis_stage_c_20260929_446644d3018d/decision.json) explicitly selects no new architecture and keeps the final holdout unopened.

A plausible causal weakness is **target-pose geometry not providing information beyond sequence and graph-density shortcuts**. The basic GATv2 layer receives target residues and structural edge features, but ordinary masked-residue prediction does not necessarily reward geometry-specific discrimination. A benefit must be established under controlled geometry changes, not assumed because a graph is supplied.

## New implementation: `src/interface_esm/pose_registration_adapter.py`

`PoseRegistrationAdapter(CrossInterfaceAdapter)` keeps *the same learnable query/key/edge/value projections* and adds an **independent registration-contrast gate**.

For binder state `h`, target state `t`, native graph `G`, and deterministic per-receiver edge-feature permutation `S(G)`:

```text
M_true = raw_GATv2_message(h, t, G)
M_null = raw_GATv2_message(h, t, S(G))
output = h + tanh(g_base) * M_true + tanh(g_contrast) * (M_true - M_null)
```

`S(G)` preserves exact graph topology and all edge-feature multisets for *each* receiving binder residue; only the association of contact-edge features to target residue identities changes. The control does **not** generate a physically plausible alternative pose. A single-neighbor graph has zero registration contrast; empty neighborhoods remain zero. Both gates start exactly at zero, giving native ESM-2 identity, and both have nonzero first-step gradient under a controlled synthetic witness. The new class plugs directly into the existing `InterfaceESM` Transformer hook.

**Novelty caveat:** This is an engineering hypothesis that closely resembles the already recorded registration/counterfactual family V12–V18, so no independent architecture novelty claim is made. It is a diagnostic successor, not a publication candidate.

## Test 1: trained original GATv2 on actual structures

`scripts/diagnose_trained_interface_pose_20261022.py` loads the **official frozen ESM-2 8M** and the repository's **unchanged archived GATv2 checkpoints** from `results/pilot_checkpoints/gatv2-{7,17,27}/best.pt`. Scores only **pilot validation** records in `results/pilot_manifest.json` with fixed masks; original five examples all have at least one nontrivially permuted edge.

| Archived training seed | Mean native minus shuffled NLL (5 val examples) | Original adapter learned gate |
|---|---:|---:|
| 7 | -0.00000186 | +0.004690 |
| 17 | -0.00000153 | -0.001937 |
| 27 | -0.00000010 | -0.000489 |

Negative means native geometry helped slightly. The effect is **effectively zero**, far smaller than a practically defensible gain, and insufficient to claim pose usefulness. The gates are near zero, suggesting the old adapter was hardly modifying ESM-2 at this checkpoint. This is a geometry-*feature registration* control with native graph edges fixed, not proof that pose is irrelevant under all methods.

Raw per-example edges, shuffled edge counts, exact NLL and plain ESM-2 score are recorded in `results/pose_registration_pilot_all3.json`.

## Test 2: new architecture trained on historical pilot

`scripts/train_pose_registration_pilot_20261022.py` trains the new `PoseRegistrationAdapter` in the original frozen ESM-2 8M after layer 3. Trains on six historical pilot complexes, evaluates on five fixed historical pilot validation examples, three epochs and three separate initializations. Never reads the pilot test for training or selection, and never opens the original larger study's sealed final holdout.

| Seed | Plain ESM-2 pilot val NLL | New adapter pilot val NLL | New minus ESM (lower better) |
|---|---:|---:|---:|
| 7 | 2.51487632 | 2.51487226 | -0.00000405 |
| 17 | 2.51487632 | 2.51486125 | -0.00001507 |
| 27 | 2.51487632 | 2.51470470 | -0.00017161 |

These improvements are **tiny**, on only five validation complexes previously used during research. They cannot support an independent benefit claim.

## Test 3: is the added contrast branch helping?

`scripts/ablate_trained_registration_pilot_20261022.py` reloads each new checkpoint, turns off the new geometry-registration contrast gate, and scores exactly the same val masks.

| Seed | Full minus contrast-off NLL | What it implies |
|---|---:|---|
| 7 | +0.00000510 | Registration path slightly harmed |
| 17 | -0.00000949 | Registration path marginally helped |
| 27 | +0.00000067 | Registration path essentially neutral |

One of three seeds had a tiny favorable effect. The contrast branch does **not** provide robust improvement. No model promotion is justified.

All ablation outputs are recorded in `results/pose_registration_train_ablation_all3.json`.

## Software and integrity

`tests/test_pose_registration_adapter.py` contains five executable tests that passed:
1. Graph topology and per-binder feature multiset preserved, without mutating the source graph.
2. Exact identity at initialization; both gate gradients nonzero under controlled nondegenerate inputs.
3. When the new contrast gate is zero, the old GATv2 adapter's behavior is reproduced.
4. Single-edge-per-binder graphs have zero registration contrast.
5. Shape checking fails closed.

An official `esm2_t6_8M_UR50D` checkpoint was reused from the existing Torch cache; **no new pretrained weights downloaded**. Original frozen V49 `src/v49_ra_sact_reference.py`, old trained checkpoints, past negative audits, PRs and all other branches are untouched.

## Reproduce

Requires Python with `torch`, `fair-esm==2.0.0`, `numpy`, and existing upstream ESM-2 8M weight cache. Run from repository root:

```bash
export PYTHONPATH=src
python tests/test_pose_registration_adapter.py
python scripts/diagnose_trained_interface_pose_20261022.py --repo . --output results/repro_pose_diagnostic.json --seeds 7 17 27
python scripts/train_pose_registration_pilot_20261022.py --repo . --out results/repro_train7.json --seed 7 --epochs 3
python scripts/ablate_trained_registration_pilot_20261022.py --repo . --out results/repro_ablation.json
```

Reproducing the ablation requires all three seed checkpoint files; the reported pilot `.pt` adapter-only checkpoints are included with this branch.

## Honest next research gate

**Do not** keep adding GATv2 capacity or repeatedly tuning on the same five pilot val examples. A materially useful next gate should be declared on a *new*, family-disjoint development resource with (1) target/binder structural coordinates, (2) reliable native vs plausible wrong-pose controls preserving confounders, (3) a task-specific objective capable of measuring a real contribution from geometry, and (4) an independently held-out end-use endpoint. Source-only V49 can later contribute mutation-response information for families with compatible measured or computational mutation landscapes; it is **not part of this actual geometry-specific experiment**. The original final holdout remains sealed.
