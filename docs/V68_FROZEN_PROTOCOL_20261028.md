# V68 protocol: audit and repair graph rotation sensitivity (2026-10-28)

Status: preregistered **before V68 experiments**. Based on original GATv2 paper supplied in project (Brody et al., ICLR 2022, arXiv:2105.14491v3) and official PyTorch Geometric GATv2Conv documentation (https://pytorch-geometric.readthedocs.io/en/latest/generated/torch_geometric.nn.conv.GATv2Conv.html).

## Why this is needed
V65 and V66 failed reproducible attention-specific benefits vs pretrained CMLM + ESM2 correction **without the extra graph**. V67 showed intact graph alignment matters strongly on FIT (not validation). Inspecting V66 code, its attention score implements the dynamic GATv2 pattern `a^T LeakyReLU(q_i+k_j+edge_ij)` with softmax over antigen neighbors, consistent in broad form with the GATv2 principle, **but not equivalent to an off-the-shelf PyG implementation** (single head, directed bipartite interchain only, no self-loops, custom edge representation). Its four edge coordinates are **normalized global Cartesian displacement XYZ plus relative distance**.

A rigid-body rotation of both chains does not change the physical complex or residue neighborhood. Global displacement XYZ rotates, so this custom graph attention may depend on arbitrary coordinate-frame orientation. This is a suspected defect, **not a proven performance cause**.

## Predefined FIT-only diagnostic
1. No V68 training and **no development VALIDATION or publisher TEST data access** for the orientation audit. Use 64 FIT complexes, deterministically first 64 sorted by SHA256('v68-rot-20261028:'+id) among 935 FIT examples; the same frozen pretrained FIT-only CMLM node/features/prior.
2. Use existing frozen V66 corrected GATv2 and mean graph model checkpoints at seeds [11,23,37,51]. Additionally original V65 no-graph seed 11 as internal invariance control, not a new trained comparison.
3. For each example, score original input and two deterministic SO(3) random rotations of **all four coordinates of both chains**. Do not recalculate pretrained CMLM outputs; this isolates the graph adapter. Graph contact topology stays fixed under global rigid rotations.
4. Record mean absolute logit change, mean absolute graph-vector change, fraction of native-AA predictions changed, and effect on FIT-only native sequence recovery (diagnostic only). Require no-graph and mean graph invariance; if not invariant, investigate code before claiming the result.
5. Independently test a candidate geometry-only correction: project each antigen-to-binder CA displacement onto an **orthonormal local frame at the binder residue** constructed from its N–CA–C geometry. Keep 3 directional cosines plus distance/12 (the same 4 edge dimensions), single-head graph architecture, optimizer budget and edge topology. This should be invariant to SO(3) global rotation while retaining signed direction relative to the local residue structure.
6. Unit tests required: SO(3) geometry produces no more than 1e-5 absolute graph-output discrepancy for connected residues, no-edge outputs exactly zero, multineighbor attention parameters receive finite nonzero gradients, and V66 old implementation is sensitive to at least one rotation on the predetermined FIT-only sample.

## Conditional controlled training
**Only if** the orientation defect is reproduced and repaired graph passes tests, train GATv2 with local-frame edge geometry at seeds [11,23,37,51], 4 epochs x 935 original FIT structures, exact V66 schedule and frozen pretrained models. Compare to unmodified same-seed **V66 mean** (mean aggregation by construction ignores the edge features apart from graph topology) and no-graph V65. Do not relabel historical V65/V66 failures. One GPU notebook, internal max 3350 sec, FIT-only input checksum/file allowlist, no internet, no validation/test inputs.

Commit the protocol, code, invariance tests, exact notebook, and frozen validator **before training**.

## Evaluation after training (if the above conditional passes)
Existing 128-family-isolated development VALIDATION only, already visited repeatedly; hence any gain is **exploratory** and not new unseen confirmatory evidence. Evaluate all four new frozen checkpoints on the same fixed prior/metrics as V66, compare against corresponding V66 GATv2 (original global direction), V66 mean graph and existing V65 no-graph. Report every seed, macro-interface and full-native recovery and descriptive family-block intervals. Do not optimize hyperparameters based on these numbers.

Success claims:
- Bug repair success = no-neighbor exact zero, local frame SO(3) invariance and relevant gradients/test controls pass.
- Attention-specific **exploratory gate** = new local-frame GATv2 beats both the existing same-seed mean and no-graph model in >=3/4 seeds with positive overall mean gains. Otherwise failed gate and preserve all evidence.
- In either case, this is solved-backbone inverse folding; no claim of affinity, experimental binder design, novel architecture, or physical RFdiffusion success.

## Preservation
GitHub original V65/V66/V67 and negative branches preserved. Publisher original final TEST remains encrypted, sealed, and absent from Windows/WLS/Kaggle training/evaluation workflows. No raw FIT or VALIDATION sequence/coordinate archives committed. All results saved with SHA256 and scripts as run.
