# Continue the geometry-signal diagnosis

This page is an operator recipe. The scientific decision rule is frozen in
[ARCHITECTURE.md](../ARCHITECTURE.md), section 29. The runner checks data,
curates a whole-component-separated cohort, runs all available tests, and then
executes Stage A, B and C. It never scores the final holdout for model selection.

The 640/90/90 cohort is now frozen at 292/58/58; see
`results/diagnosis_cohort_20260929_446644d3018d/`. On a fresh machine,
verify and decompress its committed `manifest.json.gz` into the study path
below. Keep the archived gzip byte-for-byte. The checksum of the decompressed
file is recorded in `summary.json`. The runner reuses an existing exact
manifest, so this avoids recreating completed curation. The full
screened-candidate archive and all prior failures remain separate.

```bash
mkdir -p runs/diagnosis-20260929-budget2-recovered
gzip -dc results/diagnosis_cohort_20260929_446644d3018d/manifest.json.gz \
  > runs/diagnosis-20260929-budget2-recovered/manifest.json
sha256sum runs/diagnosis-20260929-budget2-recovered/manifest.json
# Expected: 8a153f32ad2f3bab6d3cf11d4e6673533bec9e87cff57281e56702da57b59274
```

## 1. Use a checkout and install the research dependencies

Use the `research/geometry-diagnosis-continuation-20260929` branch in a fresh
checkout on the machine that has the PINDER data. From the repository root:

```bash
python -m pip install -e ".[test,research,pdf]"
python -m pytest -q -rs
```

Record the actual Python, PyTorch, fair-esm and NumPy versions. If using
PyTorch 2.2.x, use NumPy 1.26.x; that older PyTorch build cannot load NumPy 2.x
in the environment used for this continuation. The three optional integration
checks need pretrained ESM weights, original PINDER files and official
ProteinMPNN weights/source. A skipped check is not a passing integration.

## 2. Place the pinned source files

Put `index.parquet` and `metadata.parquet` side by side in
`runs/diagnosis-data/`. Keep the selected PDB cache under
`runs/diagnosis-data/pdbs/`. Historical manifests remain at
`results/pilot_manifest.json` and `results/expanded_manifest.json`.
The full PINDER structure archive is not required; curation fetches selected
bound structures. It may need network access to `pinderdata.org` for PDBs.

The runner verifies the exact release SHA256 values in `cohort.py`, validates
both historical manifests, and refuses mismatched bytes. Choose a **new**
study directory; do not reuse an earlier experiment directory for a changed
protocol.

## 3. Verify the source without starting a fit

```bash
python -m interface_esm.continuation \
  --index runs/diagnosis-data/index.parquet \
  --cache runs/diagnosis-data \
  --manifest runs/diagnosis-20260929-budget2-recovered/manifest.json \
  --study runs/diagnosis-20260929-budget2-recovered \
  --historical results/pilot_manifest.json results/expanded_manifest.json \
  --counts 640 90 90 \
  --preflight-only
```

An error here means no cohort or experiment was started. Fix the path or supply
the pinned bytes; never change the expected checksums to make an arbitrary file
pass.

## 4. Curate, test and run the predeclared stages

Repeat the same command without `--preflight-only`, adding
`--integration-tests` when the official ESM checkpoint and pinned PINDER
fixture can be downloaded. Add `--proteinmpnn-dir PATH` when the official
ProteinMPNN source and weight are present. The test report records which
integrations were requested and which checks were skipped. The first pre-filter
budget of 640/120/120 failed before leakage screening: only 94 validation
candidates satisfied the fixed input rules. Its progress and log are preserved
in `results/diagnosis_prefilter_20260929_5af4423554ca/`. **Before any new model
fit**, the revised candidate budget was declared as 640 train / 90 validation /
90 test. Keep `--counts 640 90 90` and the frozen study path above in the run command.
The manifest is
written only if at least 200 / 30 / 30 examples survive whole-component
screening. Failed attempts get distinct write-once evidence files in the cache.

After the cohort freeze, the runner saves a test report and invokes the existing
diagnosis driver: eight Stage A graph choices, six Stage B layer/rate choices
(one repeats an A configuration), then 18 Stage C scope/geometry/seed runs.
Completed run folders are reused on exact resume. Watch
`protocol.json`, `run_index.json`, `screen_selection.json`,
`validation_summary.json`, and `decision.json` in the study directory.
Do not choose a configuration by an older test score.

If curation fails, keep its attempt files and report the counts. A further
candidate budget must be declared before another run, without inspecting model
scores. If the validation gate fails, report that result and leave the new final
holdout untouched. A passing cross/both screen still requires independent
confirmation before the proposed matched G+/G- architecture starts.

If the network proxy rejects a PDB or times out, the downloader retries over a
persistent HTTPS session. Continued transport failure **aborts** curation; it
must not be counted as a biological exclusion or used to freeze a biased cohort.
Preserve the interrupted progress and console log in a new evidence directory,
then resume under a new study name after repairing transport. Genuine missing
official PDBs (404/410) remain input exclusions. The first transient-network
attempt and its reason counts are preserved in `results/diagnosis_transport_20260929_8ec22a0a7414/`.

## 5. Beginner explanation

A *candidate* is a downloaded complex before leak screening. A *component*
groups complexes linked by either partner's sequence family, official cluster,
PDB or source hash. If one component touches an old experiment or two official
splits, all its new examples are excluded. The final test split can be included
in this identity check without feeding its amino-acid labels to a model.

Stage A asks which graph neighborhood and geometry carry usable signal. Stage B
asks where in ESM-2 and at what learning rate to intervene. Stage C repeats the
selected choices over seeds and separates target-to-binder, binder-internal and
combined context. Validation selects; the untouched final holdout is reserved
for a later, single confirmation.
