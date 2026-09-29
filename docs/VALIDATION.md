# Frozen larger-cohort checkpoint: 2026-09-29

The separate recovered 640/90/90 candidate attempt passed the fixed whole-
component screen and froze 292 train / 58 validation / 58 reserved final-test
complexes. The manifest content SHA256 is
`446644d3018ddb0089e04e7c32218625a8e8eec178d049b0316e9e2b8b4fe25f`.
All 408 retained examples have distinct PDB IDs. A second record audit found
no cross-split official/homology/source/component key overlap and no historical
component overlap. The complete suite passed **56 tests** with all three opt-in
integrations, plus one warning from the unchanged upstream ProteinMPNN source.

The exact raw manifest and full screened-candidate snapshot are committed as
deterministic gzip files in `results/diagnosis_cohort_20260929_446644d3018d/`.
Its `summary.json` records raw and archive hashes; `curation_attempt.json` keeps
all 1,004 exclusions. The original 640/120/120 quota failure and transport
failure remain at their earlier paths. The predeclared Stage A -> Stage B ->
Stage C study is running on this manifest; no Stage C decision exists yet.
The new final holdout has not been scored.

# Candidate-budget amendment: 2026-09-29

The repaired, pinned-input 640/120/120 curation reached its training quota of
640 but exhausted all fixed-eligibility validation candidates at 94/120. It
stopped before test selection, component screening, cohort freeze or model
training. The 640/120/120 record, reason counts and raw log are preserved in
`results/diagnosis_prefilter_20260929_5af4423554ca/`; the earlier
transport-interrupted attempt remains separately preserved below.

Without inspecting any new model result, the next *candidate* budget was
declared as 640/90/90. The 200/30/30 retained minimum, source SHA256 values,
whole-component leakage rule, frozen masks, Stage A/B/C grid, validation gate
and final-holdout reservation remain unchanged. The operator command now takes
`--counts 640 90 90` and uses a new study directory. An early quota failure is
now automatically written to a distinct immutable evidence file.
After this code change, the complete suite with all three opt-in integrations
enabled reported **56 passed, 1 upstream ProteinMPNN deprecation warning**.

# Official source and transport checkpoint: 2026-09-29

Downloaded the official PINDER 2024-02 full index (124,511,839 bytes, SHA256
`ced1936c4f36ea79161579df8d4b23bb4862b9c88f30af9defeeb85af99adac4`)
and metadata (103,835,983 bytes, SHA256
`3e3cfdc21d6c685891d6732edda13fea9d5566d056dfea56a2ae902ab80b4e6c`).
Restored the two historical manifests directly from their GitHub blobs and
verified the Git blob hashes and internal manifest checksums. The documented
source preflight passed. The source files and PDB cache are gitignored.

The first 640/120/120 attempt was interrupted after 64 train candidates were
accepted because a transient proxy tunnel 403 accounted for 5,237 of 5,376
logged exclusions. A previously rejected PDB subsequently downloaded. This was
a **transport interruption**, not a leakage-screen cohort failure. No new
manifest was frozen and no Stage A/B/C fit started. The raw progress, console
log, hashes and summary are preserved under
`results/diagnosis_transport_20260929_8ec22a0a7414/`.

The downloader now reuses HTTPS sessions, retries transient failures, decodes
CDN gzip transfers before caching PDB bytes, and aborts after persistent
transport failure. The complete suite with all three opt-in integrations
enabled passed: **54 passed, 1 upstream ProteinMPNN deprecation warning**.
The official ProteinMPNN source and CA weight bytes match the SHA256 values in
the earlier baseline provenance record. Test success validates software and
input plumbing; it does not establish target-interface usefulness.

# Runner continuation check: 2026-09-29

`python -m pytest -q -rs` on the continuation snapshot reports **47 passed,
3 skipped**. The two added tests check fail-closed behavior before any study
directory is created and verification of pinned source/historical manifest
identity. The three skips are opt-in tests requiring the official ESM checkpoint,
PINDER fixture, and ProteinMPNN source/weight. The CLI preflight was also run
with the documented file paths: it rejected the absent index, metadata and two
historical manifests and did not create a study. This is a software result, not
a cohort freeze or a geometry-signal measurement. The previous 45-pass check
below remains the historical component-screening checkpoint.

# Continuation check: 2026-09-29

Recovered source from main `ab7760e`; the session's scratch directory had no
Git checkout, no uncommitted component changes, and no PINDER source cache.
Two documented candidate budgets remain unsuccessful: 280/70/70 -> 193/50/49,
and 400/70/70 -> 181/47/45. No new manifest or Stage A/B/C result was made.
The official final holdout was not scored.

This continuation added whole-component screening and write-once failed-attempt
evidence; two synthetic tests exercise transitive historical and cross-split
links. A sandbox where the current PID is absent from psutil's process table
now returns null RSS telemetry instead of failing scoring. Using Python 3.12,
torch 2.2.2, NumPy 1.26.4, fair-esm 2.0.0, the complete locally available suite
reported **45 passed, 3 skipped** with `python -m pytest -q`. The skipped
integrations need pretrained weights, real PINDER files or ProteinMPNN assets;
this is not the earlier all-opt-ins 45-test result or the reported uncommitted
47-test state. No empirical improvement claim follows from these checks.

# Geometry diagnosis continuation: 2026-09-22

Branch `research/geometry-signal-diagnosis`, from main `3401804e`, draft PR #4.
The old pilot/expanded experiments are preserved; they were not rerun for tuning.

Executed software validation: **45 passed, 1 upstream warning in 8.90 seconds**
with RUN_PRETRAINED=1, RUN_REAL_DATA=1 and PROTEINMPNN_DIR pointing to the cached
pinned official implementation. This includes nine new diagnosis checks:
CA/frame graph invariance, bounded kNN and missing-atom behavior, three zero-gated
subarchitectures, intrachain prediction independence from target tokens, fixed
masks across graph choices, linked components, exact interrupted/resumed learning
and validation-gate logic. Tests explicitly track dataset requests and assert
that the diagnostic trainer never requests the test split. No research gain is
inferred from these tests.

Curation initially stopped on a Bio.PDB PDBConstructionException: invalid/missing
B factor at line 51. The new curator now catches that named input exception and
records the rejected example; the reference parser remains strict and unchanged.
The initial index download bound was too small for the full index; a bounded
streaming download fetched 124,511,839 bytes and its hash is pinned. Released
length metadata now filters candidates before structural downloads, followed by
coordinate checks. Final cohort and empirical results are recorded only after
completion.

The canonical beginner explanation is ARCHITECTURE.md section 29. Historical
validation records below describe earlier repository states.

# Executed validation record

PR #2 was merged externally at `7cc841c` while this task was running; its main merge is `1a50696`. Final reports/results are a follow-up in draft PR #3.

## Current branch: research/non-de-novo-mvp, 2026-09-21

Original main: `9d438070901d95b5bdc970de2e2d7f797b3f8836` (PR #1 merged).
The initial unchanged-main audit passed 27 tests. The preserved trainer/pilot
commit `357b82e` passed 34 tests with all integration opt-ins enabled.
After adding optional N/CA/C frames and a seed-aggregation test, the suite passed
**36 tests, 1 upstream warning in 29.35 seconds**. Executed on Windows CPU,
Python 3.12.14, PyTorch 2.14.0+cpu, fair-esm 2.0.0. The warning is official
ProteinMPNN's deprecated torch.cross default; no upstream code was modified.

PowerShell invocation:

```powershell
$env:RUN_PRETRAINED='1'
$env:RUN_REAL_DATA='1'
$env:PROTEINMPNN_DIR=(Resolve-Path runs/proteinmpnn).Path
python -m pytest -q
```

New tests cover immutable manifest checksums, fixed masks/order, matching paired
IDs/masks, known metric arithmetic, exact resumed versus uninterrupted learning,
frozen-backbone gradients, homology grouping, rigid superposition, official
ProteinMPNN hidden-label independence, invariant local frames, degenerate/missing
frame masks, zero-gate identity with 33-feature graphs and metric aggregation
across seeds. A first geometry test accidentally supplied a masked target; the
reference validation correctly rejected it. The test fixture was corrected to
keep the target unmasked, then passed. No reference core validation was weakened.

`model.py`, `adapter.py`, `graph.py` and `objectives.py` have no diff from main.

## Preserved original pilot

`results/pilot_manifest.json`: 6 train, 5 validation, 6 test complexes; 72 recorded
exclusions. `results/pilot_results.json`: three epochs at seeds 7,17,27 for each
of mean/GAT/GATv2. Plain ESM uses identical held-out masks. Nine best/last adapter
checkpoints, optimizer state, configs and histories are committed under
`results/pilot_checkpoints/`. Upstream ESM weights are not vendored.

Executed command:

```text
python -m interface_esm.experiments --manifest results/pilot_manifest.json --output runs/mvp-pilot --epochs 3 --seeds 7 17 27
```

GATv2 mean paired family NLL difference versus ESM-2: +0.0000194046,
95% family-bootstrap interval [-0.0000633670, +0.0001178185]. Top-1 and Top-5
unchanged. **No demonstrated improvement**. Six test families and 29 masked
residues are not a publication benchmark. This did not train or test a
counterfactual objective.

`results/proteinmpnn_pilot.json` contains actual official CA-ProteinMPNN inference,
source/checkpoint hashes and conditioning caveats. NLL 1.641375, Top-1 0.597222,
Top-5 0.826389 versus ESM NLL 2.908962, Top-1 0.083333, Top-5 0.458333. Different
structural information and possible pretraining overlap prevent a clean causal
architecture comparison. No ESMC/LM-Design results have been produced.

`results/geometry_sources.json`: three usable apo/hybrid pairs and three usable
predicted pairs, with three exclusions per source. Each was scored at three
GATv2 seeds. Native-assisted monomer alignment, not blind docking, determines the
pose. Raw source metadata and paired metrics are preserved. Controlled binder
translations 0.5/2/5 Angstroms are stored per pilot run; these are not matched
plausible wrong geometries. The source runner explicitly rejects frame checkpoints
until that path is implemented, rather than silently using 16-feature graphs.

## Expanded data and external comparison

A second immutable manifest was curated from the same pinned PINDER mini-index,
requesting up to 20 per split, length 20..512. It contains 20 train / 6 validation /
10 test complexes, 92 exclusions. Training spans 9 PDBs and 14 target sequence
families; validation/test have 6/10 PDBs respectively. This expansion is still a
small development sample with previously inspected test examples.

Official CA-ProteinMPNN ran on the expanded identical mask protocol and recorded
NLL 1.888560, Top-1 0.475000, Top-5 0.862500 in
`results/proteinmpnn_expanded.json`. Its source and checkpoint are pinned as in
the original pilot. It sees all-chain CA structure; CIGAT sees interface features.

## Completed expanded geometry ablation

Executed both commands with the same immutable expanded manifest:

```text
python -m interface_esm.experiments --manifest results/expanded_manifest.json --output runs/expanded-ca --epochs 15 --seeds 7 17 27 --geometry ca
python -m interface_esm.experiments --manifest results/expanded_manifest.json --output runs/expanded-frames --epochs 15 --seeds 7 17 27 --geometry frames
```

18 runs completed, 150 optimizer steps each, selecting by validation. The two
plain-ESM baseline rows are numerically identical. The expanded CA GATv2 mean
test delta NLL is +0.000454736 (95% family interval [-0.000374448,+0.001190471]);
frame GATv2 is +0.000064699 ([-0.000113490,+0.000243915]). Frame validation delta
is +0.000173834 ([+0.000061419,+0.000299401]). No demonstrated useful geometry
signal; no matched-decoy or counterfactual training was executed. Complete
results and all best/last configs/checkpoints are committed under `results/`.
Runs executed concurrently on CPU, so their elapsed times are not directly
comparable with the earlier serial pilot.

The architecture PDF is generated from ARCHITECTURE.md. All 32 rendered pages were visually inspected via contact sheets, with dense result pages inspected at readable size. Extracted text was checked for empty pages and replacement/black-square glyphs. All 54 saved best/last checkpoint copies were verified byte-identical to their run originals. Core model files remain
unchanged. No RFdiffusion/de novo or larger-backbone experiment was executed.

## Historical checks below

The following records describe earlier repository states. Their unimplemented
status statements are historical and superseded by the current record above
and the canonical ARCHITECTURE.md.

# Validation record

Standalone migration revalidation (2026-09-21): editable installation now resolves
to the new repository's `src/interface_esm/`; all **18 tests passed in 3.29 seconds**
with `RUN_PRETRAINED=1`. No research architecture change was made during migration.
The reliability-aware extension in RESEARCH_DECISION.md remains a proposal.

Run date: 2026-09-21. Platform: Windows, CPU, Python 3.12.14,
PyTorch 2.14.0+cpu, fair-esm 2.0.0, pytest 9.1.1, NumPy 2.5.3.

## Executed checks

Editable installation via `python -m pip install -e ".[test]"` succeeded.
With `RUN_PRETRAINED=1`, `python -m pytest -q` completed:

**18 passed in 2.97 seconds** on the warmed local environment. The official
checkpoint had already been downloaded by the separate pretrained test run.
Timing is a local observation, not a training/inference benchmark.

Coverage includes zero-gate exact identity to upstream ESM-2; graph and relative
geometry sensitivity; common rigid-transform invariance; unchanged independent
target encoding; isolated-node identity; edge-order invariance; frozen-backbone
gradient checks; gate-first/message-next learning; hook cleanup on exceptions;
masking; invalid coordinates/duplicate edges; runnable baseline output contracts;
explicit failures for unconnected external baselines; and a common-neighbor
GAT/GATv2 ranking example. The checkpoint-backed test repeats identity, geometry
sensitivity, empty-interface identity and rigid-transform invariance on pretrained
`esm2_t6_8M_UR50D`, not just a random test model.

## Official-checkpoint smoke step

`python -m interface_esm.smoke --pretrained` ran one adapter optimization step
using fabricated coordinates and a four-residue artificial sequence:

| Observation | Value |
|---|---:|
| Adapter trainable parameters | 84,033 |
| Total model parameters | 7,596,507 |
| Initial maximum difference from base logits | 0.0 |
| Masked loss before step | 4.14001894 |
| Gate gradient | 0.03101498 |
| Gate after one step | -0.00100000 |
| Maximum logit change after step | 0.00060368 |
| Backbone received parameter gradients | No |

These values demonstrate executable wiring and gradient flow only. They are not
sequence-design accuracy, learned geometric recognition, improved affinity or
evidence of generalization. No real-data training or scientific benchmark was run.

## Remaining validation

GPU/mixed precision, batching, full external ESMC/ProteinMPNN runners, an official
PST reproduction, real-structure alignment/splits, multi-seed training and biological
evaluation are not covered. The MVP explicitly supports one unpadded complex per
forward and eager execution. Literature/repository claims were inspected but not
independently reproduced.


## Frozen Stage C completion, 29 September 2026

GitHub Actions [run 36583500981](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/36583500981) completed the unchanged 18-replication diagnosis and committed `results/diagnosis_stage_c_20260929_446644d3018d/`. The workflow verified the decompressed manifest SHA256 `8a153f32ad2f3bab6d3cf11d4e6673533bec9e87cff57281e56702da57b59274` and both A/B archive hashes before fitting. The run index has 31 unique A/B/C fits, of which 18 have five-epoch Stage C configurations. Three seeds are present in each of six scope/geometry groups. The archive's summary records the six chunk hashes and full tar SHA256 `ae200e9857fe0befbb7e65b1d84f74ad2f320541e03b8d7ff3f81a35a5eb7efb`.

Independent reading of every C run's `paired_validation` entry found a positive bootstrap 95% upper bound for every seed, although every mean delta was negative. Hence no cross/both group passed the predeclared replicated criterion. The saved decision has no selected candidate, marks validation gate false, final holdout false and counterfactual implementation false. The per-group values and limitations are in the Stage C README. This is a negative empirical result.

The hosted source suite reports **53 passed, 3 skipped**; the skipped optional PINDER/ESM and ProteinMPNN integrations are not counted as successes in that run. The earlier cohort archive's separate integration-enabled report is **56 passed**, one upstream warning. No final-test confirmation, matched-pose G+/G− training, or biological binding experiment was conducted.
