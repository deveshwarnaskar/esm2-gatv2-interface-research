# Frozen rank-transfer performance challenge

This is standard calibrated weighted-Borda aggregation, not a novel neural
architecture. The operator's output is dimensionless ranking utility. Exact
source hashes, controls, candidate grids, bootstrap and strict decision rules
are in `docs/RANK_TRANSFER_CHALLENGE_FREEZE_20261010.md`.

## Score-only API

```python
from interface_esm.rank_sibling_transfer import transfer_rank_landscape

utility, weights = transfer_rank_landscape(
    [[1., 2., 4., 3.], [5., 3., 1., 2.]],
    [0, 1], [1., 2.], [0.1, 0.8], tau=0.1, beta=2.,
)
```

For position panels supply `groups`, an exact partition of column indices.
The prediction API accepts no target query outcome. These settings are merely
an artificial API demonstration, not validated defaults or a biological claim.
The existing 20-AA tilt can consume explicitly supplied all-20 utilities; no
19-to-20 WT imputation is authorized or done by this experiment.

## Reproduce the frozen experiment

Use the repository's existing development environment (NumPy, SciPy, Torch,
Biopython, pytest and existing source-reader dependencies). No GPU, new ESM
weights, paid API or structure prediction is needed. JUN/SH3 old scripts are
imported for source loading, access and baseline helpers only; their old main
experiments and confirmations are not called.

Public source recovery is documented in the inherited
`results/independent_v35_v36_audit_20261010/source_recovery.json` and
`research/exact_sact_sh3_20261010/fetch_sources.py`. Reuse only files matching
the exact manifests; do not use the unrecovered original SH3 sequence TSV.

After verifying every source and frozen GitHub file at the published freeze
commit, record that commit and verification in
`research/rank_transfer_20261010/pre_scoring_remote_verification.json`.
Do not fabricate this record from an unverified local checkout.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python research/rank_transfer_20261010/run.py \
  --jun-workbook /path/to/jun_workbook.xlsx \
  --jun-partners /path/to/partners.tsv \
  --sh3-dir /path/to/author_dms_files \
  --freeze-commit PUBLISHED_FREEZE_COMMIT \
  --output results/rank_transfer_20261010/result.json
```

The runner refuses to overwrite an existing output, verifies its implementation
and source manifests, and records failures/aborts. All comparator arms and
diagnostic arms are reported; only the prespecified RANK_BOTH challenger can
pass this development-upgrade gate. A better diagnostic arm cannot substitute
for it after scores. Original protected final holdout stays sealed.

Focused tests: `python -m pytest tests/test_rank_sibling_transfer.py -q`.
Full suite: `python -m pytest -q`.
