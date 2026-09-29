# ESM-2 + GATv2 interface research

**Status: trained development prototype; improvement and counterfactual hypothesis not established.**

This is the separate research repository. It contains none of the older numbered
tutorials. Those remain in `deveshwarnaskar/esm2-gatv2-proj`.

The code puts one target-to-binder graph adapter inside frozen ESM-2. Tests show
that it can change amino-acid predictions correctly as a computation. They do
**not** show that the predictions are better, or that a designed protein binds.

## Read only these first

1. [Canonical architecture](ARCHITECTURE.md) - inputs, outputs, mathematics, code-reading order and actual evidence.
2. [Validation](docs/VALIDATION.md) - executed tests and experiments.
3. [Novelty audit](docs/NOVELTY_AUDIT.md) - prior art and the bounded candidate contribution.
4. [Continue the geometry diagnosis](docs/RUN_DIAGNOSIS.md) - pinned data preflight, cohort freeze, tests, and Stage A/B/C commands.

## The stronger research question

**When should ESM-2 trust target-interface geometry, and can GATv2 improve
predictions with useful geometry without harming them when geometry is wrong?**

This is a proposed direction to test. The code includes deterministic real-data training, optional local frames and measured pilots. Matched counterfactual training remains conditional and unimplemented. ESM-2 and GATv2 remain the core components.
Neither architectural novelty nor better biological performance is established.

## Simple layout

```text
README.md                 start here
STATUS.md                 evidence and unfinished work
src/interface_esm/        model code, with teaching docstrings
tests/                    software checks
docs/                     theory, prior art and experiment plans
pyproject.toml            installation and test configuration
```

Code reading order: `graph.py` -> `adapter.py` -> `model.py` -> `objectives.py`
-> `baselines.py`. `smoke.py` runs an artificial one-step example.

## Run it

Use a fresh Python 3.10+ environment and an appropriate PyTorch installation.

```bash
python -m venv .venv
# PowerShell: .venv\Scripts\Activate.ps1
# Linux/macOS: source .venv/bin/activate
python -m pip install -e ".[test]"
python -m pytest -q
python -m interface_esm.smoke
```

For the official pretrained ESM-2 8M checkpoint:

```powershell
$env:RUN_PRETRAINED="1"
python -m pytest -q
python -m interface_esm.smoke --pretrained
```

Linux/macOS: `RUN_PRETRAINED=1 python -m pytest -q`.
Without checkpoint opt-in, one integration test is skipped; the remaining tests
use tiny random weights in the actual ESM-2 implementation. Artificial smoke-test
loss is not a benchmark result. ESMC runs separately because its distribution and
fair-esm share the `esm` import name.

## Detailed documents

- [Novelty audit](docs/NOVELTY_AUDIT.md), including the LM-Design correction
- [Project specification](docs/PROJECT_SPEC.md)
- [Theory](docs/THEORY.md)
- [Experiment matrix](docs/EXPERIMENT_MATRIX.md)
- [Paper outline](docs/PAPER_OUTLINE.md), conditional on results
- [Validation record](docs/VALIDATION.md)
- [Origin and preservation record](docs/REPO_AUDIT.md)

Tubulin/longevity is an optional future case study, not the primary validation.
