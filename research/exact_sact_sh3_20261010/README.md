# Sequence-anchored sibling transfer: runnable computational checkpoint

This package implements the frozen V36 raw-calibration operator and its matched controls. It is a research estimator for predicting a new interaction partner's mutation landscape using complete measured sibling landscapes and a small calibration panel. It is not a validated de-novo binder generator. Novelty claim: NONE.

## Reproduce the SH3 checkpoint

From the repository root, using Python 3.12:

```bash
python -m pip install numpy==2.3.5 pytest==9.1.1
python -m pip install torch==2.5.1 --index-url https://download.pytorch.org/whl/cpu
python -m pip install fair-esm==2.0.0 biopython psutil requests
python research/exact_sact_sh3_20261010/fetch_dms.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 python research/exact_sact_sh3_20261010/run.py --dms-dir research/exact_sact_sh3_20261010 --output research/exact_sact_sh3_20261010/reproduced_result.json
python -m pytest -q tests/test_sequence_anchored_transfer.py
python -m pytest -q -ra
```

The source fetcher downloads only the eight public, commit-pinned yeast SH3 assay files. The runner verifies their SHA-256 hashes before use. Frozen partner sequence bytes and accession/sequence versions are already committed. No ESM or ProteinMPNN checkpoint is downloaded or evaluated by this stress test; torch is required because existing repository helper modules import it.

Do not overwrite committed original results. The example writes the new reproduction to a separate path. Compare per-partner metrics, fold choices and gates with `results/exact_sact_sh3_20261010/result.json`.

## Reusable operator

```python
import numpy as np
from interface_esm.sequence_anchored_transfer import transfer_landscape

# Two complete source sibling landscapes; only target support is provided.
source = np.array([[1., 2., 3.], [1., 3., 10.]])
prediction, weights = transfer_landscape(
    source,
    calibration_indices=[0, 1],
    target_calibration=[1., 2.],
    sequence_distances=[0., 0.5],
    tau=1., beta=4.,
)
```

Use `PYTHONPATH=src` when running outside pytest. The target's unmeasured mutation outcomes are not an argument to this API. Tau/beta selection belongs to the outer training-partner validation procedure, not to this single prediction call.

Weights satisfy `w = softmax(-raw_calibration_MSE/tau - beta*normalized_sequence_distance)`; predicted scores are `w @ source`. The API returns predicted assay scores and normalized sibling weights, not amino-acid design probabilities.

## Frozen scope and conclusions

- Original JUN matched-control result: positive sequence contribution, preserved in the inherited independent audit.
- SH3 raw-operator stress test: formal FAIL. Exact primary metrics and CIs are in the result report.
- Original SH3 sequence TSV's byte-identical reproduction remains BLOCKED because its bytes are untracked. This package transparently uses independently pinned canonical UniProt records, with matching published partner lengths. No original-hash equivalence is claimed.
- Eight SH3 partners constitute one protein-family development dataset; reused-family results are not fresh blinded confirmation.
- Complete sibling experimental landscapes are a substantial input requirement. This is not zero-measurement prediction for arbitrary new proteins.
- Source scores retain growth-derived `dF` semantics. They are not interpreted as affinity or binding energy.
- No validated normalization into a 20-AA generative design distribution has been established here.
- Generic calibrated neighbor transfer, softmax weighting, ridge and collaborative filtering are prior art. The sequence prior is a standard source-weighting idea; worldwide mechanism novelty remains unclaimed.
- All prior failures and the original protected final holdout remain preserved.

Read `docs/EXACT_SACT_SH3_FREEZE_20261010.md` for the protocol and `docs/EXACT_SACT_SH3_RESULT_20261010.md` for the complete result and claim boundary.
