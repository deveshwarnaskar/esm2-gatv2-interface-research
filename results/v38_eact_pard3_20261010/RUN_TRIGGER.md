# V38 corrected pre-score run trigger

The first two CI attempts stopped at focused tests before any outer score was computed. The source-numbering and ACST-ridge equivalence corrections are already committed. The remaining missing helper is now implemented locally with the exact ACST centered-calibration MSE formula, and the frozen scorer/tests point to that auditable runtime wrapper. The frozen V38 protocol, grids, splits, calibration budget, metrics, thresholds, ESM checkpoint, and protected-holdout status remain unchanged.
