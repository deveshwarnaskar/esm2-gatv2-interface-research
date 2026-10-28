> **Historical status only (September 2026).** This file records prior PINDER/ESM/GAT experiments. For the **separate V65–V74 antibody sequence-recovery continuation as of 28 October 2026**, see [the current research index](docs/V65_V74_RESEARCH_INDEX_20261028.md); for V49 RA-SACT, see [README](README.md). These projects must not be presented as one validated architecture.

---

# 30 September 2026: adaptive fold-plus-sequence successor completed, negative

The three-seed equal-budget fold-plus-sequence ablation completed on the same 228/64 train-derived split: mean family-macro NLL **2.894063** and delta versus frozen ESM-2 **−0.029867 [−0.064706, 0.005195]**. It was worse on average than intra-only (+0.003938 NLL), intra-wide (+0.001189), joint (+0.003616), and sequence-wide (+0.002640); all four direct family-bootstrap intervals cross zero. The stronger training-probe gain (−0.083447) did not generalize. Its [full three-run archive](results/fold_sequence_successor_20260930_1a12e6af/README.md) preserves seed histories, per-example results, checksums and the paired summary. [Hosted run 36736878797](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/36736878797) and [verification run 36736878654](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/36736878654) succeeded; the latter reports 74 passed, 3 optional skips.

The smaller intra-only arm is the economical exploratory reconstruction control, not a validated binder/pose mechanism. Stop selecting architectures on these reused development families. V1–V4 per-example physical-control failures are [durably archived](results/pose_controls_v1_v4_20260929/README.md). Independent family-separated data, a frozen graph-blind intrachain control and physically matched alternative target poses are needed for stronger mechanistic claims. No larger ESM-2 is justified by these results. PR #5, the original 58 validation examples and 58 final-test holdout remain untouched.

---

# 30 September 2026: complete successor comparison and narrower experiment

The PR #6 branch now archives all **24** five-epoch fits (8 arms × seeds 7/17/27), their 4.87 MB of complete per-seed JSON, SHA256 index, and family-paired aggregate at [results/successor_factorized_20260930_1a12e6af/](results/successor_factorized_20260930_1a12e6af/). The 228/64 train-derived split had 35 development families. Intra-only reached family-macro NLL 2.890125; joint reached 2.890447; joint minus sequence-wide was −0.000976 [−0.015367, 0.012265] and joint minus intra-wide −0.002427 [−0.012352, 0.006607]. Pose-only was weaker on average. The physical V1–V4 wrong-pose feasibility gate failed, so there is no matched native-versus-wrong-pose performance result. The original 58 validation and 58 final holdout were not evaluated. These are exploratory residue-reconstruction results, not binding or novelty evidence.

A new [exact-mechanism prior-art audit](docs/EXACT_MECHANISM_PRIOR_ART_20260930.md) found extensive structural PLM and target-conditioned binder design precedents; no architecture novelty is claimed. The evidence motivates a narrow **target-sequence plus binder-intrachain** ablation without the pose branch, at 229,575 parameters, ESM-2 8M, with the equal-budget [frozen exploratory protocol](docs/FOLD_SEQUENCE_PROTOCOL.md). Its reused inner development set cannot provide independent confirmation. PR #5 stays unchanged.

---

# Exploratory successor after negative Gate C, 29 September 2026

The separate successor branch contains a conservative prior-art comparison, a factorized target-sequence/pose/intrachain adapter candidate and a proposed exploratory comparison protocol. Its model performance and scientific novelty are **unvalidated**. The original final holdout remains sealed. The earlier Gate C diagnosis below is the frozen result on PR #5.

---

# Completed Gate C diagnosis, 29 September 2026

The frozen 292/58/58 PINDER study completed all 18 Stage C replications on seeds 7/17/27 after the archived eight Stage A and six Stage B screens. The run index has 31 unique fits, with Stage B reusing one A configuration. The registered validation-only decision is **negative**: all six scope/geometry groups fail the three-seed family-bootstrap gate. Every cross/both replicate has a positive 95% upper bound; the best pooled family-macro NLL (both/frames, 2.71606) has a paired delta of −0.01149 with interval [−0.04663, 0.02267]. Small average gains do not establish reproducible target-interface utility. The reserved final test remains unscored. The matched G+/G− architecture is not started.

Complete results, checkpoints, hashes and the decision are under `results/diagnosis_stage_c_20260929_446644d3018d/`. Hosted [run 36583500981](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/36583500981) succeeded. Its suite recorded 53 passed, 3 optional integrations skipped; the earlier cohort archive separately records 56 integration-enabled passes. The novel architecture question is unresolved. A successor must be studied on a separate branch under new preregistered controls and fresh prior-art audit. PR #5 remains the draft diagnosis checkpoint.

---

# Current continuation checkpoint, 29 September 2026

The larger leakage-controlled diagnosis cohort is **frozen** from the pinned
official PINDER 2024-02 index and metadata. Their SHA256 values are
`ced1936c4f36ea79161579df8d4b23bb4862b9c88f30af9defeeb85af99adac4`
and `3e3cfdc21d6c685891d6732edda13fea9d5566d056dfea56a2ae902ab80b4e6c`.
Both historical manifests passed their embedded hash checks. The amended,
predeclared **640/90/90 candidate** attempt retained **292 train / 58
validation / 58 reserved final-test** complexes after whole-component screening,
above the fixed 200/30/30 minimum. Its immutable manifest content SHA256 is
`446644d3018ddb0089e04e7c32218625a8e8eec178d049b0316e9e2b8b4fe25f`.
The manifest, complete screened-candidate snapshot, exclusions, logs and
checksums are preserved at `results/diagnosis_cohort_20260929_446644d3018d/`.
The earlier failed 640/120/120 attempt remains at its original path.

The full suite on this recovered machine passed **56 tests**, including the
pretrained ESM-2, real PINDER fixture and official CA-ProteinMPNN integrations;
one warning comes from upstream ProteinMPNN. A separate retained-record audit
found 408 unique PDBs, no shared official/homology/source/component key across
splits, and no component shared with the historical manifests. The predeclared
Stage A -> Stage B -> Stage C runner has started on this frozen cohort. Until
`decision.json` exists, there is **no new validated geometry-signal result**.
The final holdout has not been scored, and the G+/G- architecture remains gated.
Current implementation is not established as an original architecture; the
primary-source comparison is in `docs/NOVELTY_AUDIT.md`. Publication and hiring
outcomes cannot be promised.

# Earlier continuation status, 29 September 2026

The continuation branch `research/geometry-diagnosis-continuation-20260929`
adds `python -m interface_esm.continuation` and the step-by-step operator guide
at `docs/RUN_DIAGNOSIS.md`. Its preflight rejects absent or mismatched pinned
sources before making a study directory; it then locks the larger cohort, saves
test evidence, and runs the predeclared Stage A -> B -> C validation study. The
local complete suite now reports **47 passed, 3 skipped** (two new runner
preflight tests added). The optional external integration checks were skipped.
No pinned data or PDB cache has become available here, so no larger cohort or
new empirical result exists. The new final holdout remains unscored.

The paragraph below records the earlier checkpoint on this branch; its 45-pass
count is historical.

The latest remote main commit is `ab7760e` (PR #4 merged). This continuation
adds component-level cohort screening, distinct immutable evidence files for
failed curation attempts, and a portable missing-RSS-telemetry fallback. The
local source snapshot passes **45 tests, with 3 integration tests skipped**.
The earlier report of 47 uncommitted tests could not be recovered: this session
received no Git checkout or previous uncommitted files.

The two documented larger-cohort attempts remain negative: 280/70/70 candidates
retained 193/50/49, then 400/70/70 retained 181/47/45 after leakage screening.
Neither met the predeclared 200-training minimum. A 640/120/120 candidate budget
is now declared in code; it has **not** been run or frozen. The pinned PINDER
index, metadata and PDB cache are absent from this execution environment, and
the PINDER data host was unreachable. The new official test subset has not
been evaluated. Stage A, B and C results do not exist yet.

After the data becomes available, run curation to a new manifest path, check
its checksum/counts/exclusions, then run `interface_esm.diagnosis` in a new
study directory. Keep all old result directories. Do not start the G+/G-
architecture until a cross/both candidate passes the validation gate and the
target-interface prerequisite is independently confirmed. See section 29.9 of
`ARCHITECTURE.md` for the exact continuation gate and limitations.

# Historical diagnosis phase

Current branch: `research/geometry-signal-diagnosis`, draft PR #4, based on main
`3401804e`. The prior evidence is preserved. The new software has optional
cross-only, intrachain-only and parallel-both GATv2 contexts; fixed-mask graph
sweeps; and per-step training diagnostics. Full suite: 45 passing tests.

Full-index cohort construction and new validation-only experiments are in progress.
No new improvement or novelty claim is established. The final holdout is reserved;
matched counterfactual training and de novo remain conditional/unimplemented.
See canonical ARCHITECTURE.md section 29 for exact subarchitectures, failures,
corrections and protocol. The earlier status below is historical.

# What is actually finished?

The canonical, detailed status and code-reading order are in [ARCHITECTURE.md](ARCHITECTURE.md), section 28. Current development is on `research/non-de-novo-mvp`, draft PR #3. PR #2 was merged externally during the session; no direct main commits were made.

Implemented: frozen internal ESM-2 intervention, asymmetric mean/GAT/GATv2, zero gate, real PINDER alignment/interface path, deterministic manifests/masking, ragged batches, trainer, adapter/optimizer checkpoints, evaluation, and optional invariant N/CA/C geometry.

Executed: the original 6/5/6 three-seed pilot; official CA-ProteinMPNN scoring; controlled translations and available native-assisted apo/predicted source tests. The 20/6/10 expanded CA-versus-local-frame experiment also completed: 18 runs, no demonstrated NLL improvement. See canonical section 28.14 for all metrics.

The original GATv2 pilot did not improve ESM-2 detectably. Software correctness is not evidence of better binding. Matched plausible decoys and counterfactual training are not yet implemented or experimentally tested. ESMC/LM-Design and larger ESM sizes have not been run. RFdiffusion/de novo is documented only.

No first-ever or publication-ready claim is supported. Historical planning documents are background; the canonical architecture supersedes their status estimates.
