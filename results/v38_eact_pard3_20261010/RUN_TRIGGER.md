# V38 corrected pre-score run trigger

The first CI attempt stopped at focused tests before any outer score was computed. This trigger follows two source-verified implementation corrections only: ParD3 context labels are zero-based in the pinned source, and ESM_RIDGE/ESM_SOFTMAX now reduce exactly to the repository ACST operators when beta=0. The frozen V38 protocol, grids, splits, calibration budget, metrics, thresholds, ESM checkpoint, and protected-holdout status are unchanged.
