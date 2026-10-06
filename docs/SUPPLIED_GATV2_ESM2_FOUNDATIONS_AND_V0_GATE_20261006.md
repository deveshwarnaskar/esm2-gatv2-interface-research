# Two supplied foundation papers and V0 mechanism gate — 6 October 2026

Source PDFs supplied by the user on 6 October:
- Brody, Alon and Yahav, [How Attentive are Graph Attention Networks?](https://arxiv.org/abs/2105.14491), ICLR 2022, arXiv v3 (26 pages).
- Lin et al., [Evolutionary-scale prediction of atomic level protein structure with a language model](https://doi.org/10.1101/2022.07.20.500902), bioRxiv December 2022 version (28 pages).

This is a source-specific addition to `SECOND_COLLISION_AUDIT_V0_20261005.md` and `ATTACHED_NOVELTY_REPORT_RAPID_DECISION_20261005.md`. No development or original validation/final holdout score was read.

| Paper | Inputs and output/objective actually studied | What it establishes for this project | What it does not establish |
|---|---|---|---|
| Brody et al. GATv2 | Graph node features; neighborhood-attended node representations, evaluated on graph tasks. It replaces the static neighbor ordering of standard GAT with query-dependent dynamic attention. | GATv2 and query-conditioned graph attention are established prior components. A target-to-binder graph using GATv2 is not a new architecture by itself. | The paper does not train a binder 20-AA output, compare the same target at controlled alternative poses, or demonstrate binding utility. |
| Lin et al. ESM-2/ESMFold | Large-scale protein **sequence** masked-token pretraining; a structure head predicts atomic protein structure from sequence; benchmarks include contacts and fold accuracy across model scales. | ESM-2 sequence embeddings and emergent structural information are established. ESM-2 8M is an appropriate small diagnostic foundation. Larger models improve some structure-prediction metrics in this paper. | It does not show that scaling the present project's model resolves the measured target-pose/design bottleneck. It does not provide the target-conditioned binder inverse-folding sequence distribution or the counterfactual matched-pose training signal. |

## Exact frozen V0 code/protocol issue

The current `src/interface_esm/counterfactual_residual.py` implements `native_log_utility = log PG(y) - log P0(y)` and `counterfactual_margin_loss = relu(m - Uplus + Uminus)`. The protocol's primary endpoint and four of its six continuation conditions are built around `Delta_pose = Uplus - Uminus`. For a matched pair P0 is identical and cancels. Therefore a V0 pass would be evidence of **pose-conditioned native-sequence likelihood ranking on the frozen six development families**, not an isolated incremental target-versus-binder mechanism, not useful binder sequences, and not novelty. The nulls still test important implementation properties. Preserve the frozen protocol as a diagnostic if it is run; do not retroactively rename its endpoint or adapt its thresholds after scoring.

## Actionable decision

Continue the full-method collision search and independently curated binder/decoy-data check before assigning new-model training compute. Any revised absolute-vs-P0 objective must be formally frozen, collision-audited, and evaluated against binder-only and complex ProteinMPNN, with identical design positions and family-clustered uncertainty. The first independent decoy source is still missing. Neither attached foundation paper fills that gap, and neither paper is evidence that model scale is the bottleneck. The original PR #5 validation and final holdout remain untouched for selection.
