# V49 RA-SACT lightweight software quickstart — 2026-10-13

## Purpose

The frozen V49 RA-SACT reference path is intentionally independent of the older ESM-2/GATv2 research stack. The final validated method is NumPy-only and does not require Torch, fair-esm, a GPU, RFdiffusion, ProteinMPNN, or any protected dataset.

Canonical scientific implementation:

- `src/v49_ra_sact_reference.py`

Minimal runtime requirements:

- Python 3.10+
- NumPy 1.26+

## Minimal setup

```bash
python -m venv .venv
source .venv/bin/activate  # Windows PowerShell: .venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -r requirements-ra-sact.txt
```

## Run the synthetic API example

```bash
PYTHONPATH=src python examples/v49_ra_sact_synthetic_demo.py
```

The demo contains no biological data. It fits a source-only policy on synthetic landscapes and then predicts one unseen synthetic target from the frozen calibration positions.

## Run the lightweight smoke tests

```bash
python -m pip install pytest>=8
PYTHONPATH=src python -m pytest -q lightweight_tests/test_v49_ra_sact_lightweight.py
```

The lightweight tests live outside the legacy `tests/` tree so they do not load the historical Torch-dependent `tests/conftest.py`.

These tests verify that:

1. the NumPy-only source-policy and prediction API returns finite predictions;
2. the source-policy fit function does not accept target evaluation outcomes or target calibration values;
3. prediction is deterministic for the same frozen calibration panel;
4. malformed calibration input is rejected.

## Exact historical regression tests

The stronger historical equivalence suite remains:

```bash
python -m pytest -q tests/test_v49_ra_sact_reference.py
```

That suite compares the compact reference implementation against archived V25/V36/V49 operators for sequence distances, ACST predictions, SACT predictions, the Mantel gate, candidate selection, and the final outer prediction. Canonical GitHub Actions run `38140133160`, job `114472131962`, completed successfully with `6 passed`.

## Scientific freeze boundary

This quickstart is software packaging only. It does not change:

- V49 architecture or policy logic;
- ACST or SACT candidate grids;
- the 12-anchor calibration budget;
- Mantel threshold or published permutation count;
- development folds or evaluation metrics;
- protected-holdout policy;
- any reported JUN, SH3, cyclin/SCAPER, or KRAS result.

The synthetic demo deliberately uses fewer Mantel permutations only to keep a non-scientific smoke run fast. Published/reproduction analyses use the frozen default of 5,000 permutations.
