# V49 frozen-source provenance repair

This directory preserves the exact small public-source artifacts already frozen by earlier project checkpoints. It changes no model, fold, metric, threshold, candidate grid, calibration budget, or scientific claim.

- `jun_partners.tsv` matches SHA-256 `681c0b921564964edd05b3fcfcd04260784908d725593bdfcc722cd2c05fa2da`. The historical raw GitHub URL pinned by earlier workflows now returns 404, so the exact prior project materialization is retained here.
- `sh3_targets_uniprot.tsv` matches SHA-256 `424a0d69d9cc11af20ab70bcdb7d7f5bef94a742fead18173eee58f43f980a30`. The exact historical TSV was recovered from the prior project materialization. A reconstruction from current live UniProt records is not byte-identical, so current records are not substituted.
- The JUN supplementary workbook remains external because it is ~34 MB. The official Springer endpoint in `SOURCE_MANIFEST.json` currently downloads bytes matching the frozen SHA-256 `05a1bb524290bd5f9c85c3cb6db6654f831b7207e397feca7fdd2cbf59b7f236`.

The original protected final holdout remains sealed.
