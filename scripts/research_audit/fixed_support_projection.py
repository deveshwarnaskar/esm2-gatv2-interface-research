"""A generic fixed-support correction prototype, not a new architecture claim.

Inputs are an observation matrix and a binary support vector. No observations,
outcome values, domain features or probability calibration are accepted here.
The matrix is frozen once constructed; changing a query/support plan requires a
new object. NumPy implementation only, for analysis rather than neural training.
"""

import numpy as np


class FixedSupportProjection:
    def __init__(self, observation_matrix, support, rcond=1e-12):
        a = np.array(observation_matrix, dtype=np.float64, copy=True)
        mask = np.array(support, dtype=np.float64, copy=True)
        if a.ndim != 2 or a.shape[1] == 0:
            raise ValueError("observation matrix must have a nonempty field axis")
        if mask.shape != (a.shape[1],):
            raise ValueError("support must match the field axis")
        if not np.isfinite(a).all() or not np.isfinite(mask).all():
            raise ValueError("matrix and support must be finite")
        if not np.all((mask == 0) | (mask == 1)):
            raise ValueError("support must be binary")
        if not np.isfinite(rcond) or not 0 < rcond < 1:
            raise ValueError("rcond must be finite and between zero and one")
        restricted = a * mask[None, :]
        _, singular, right_t = np.linalg.svd(restricted, full_matrices=False)
        threshold = rcond * singular[0] if singular.size else 0.0
        keep = singular > threshold
        basis = right_t[keep].T
        projector = basis @ basis.T
        for value in (a, mask, projector, singular):
            value.setflags(write=False)
        self.observation_matrix = a
        self.support = mask
        self.projector = projector
        self.singular_values = singular
        self.rank = int(np.sum(keep))
        self.rcond = float(rcond)

    def _field(self, field):
        x = np.asarray(field, dtype=np.float64)
        if x.ndim == 0 or x.shape[-1] != len(self.support):
            raise ValueError("last field dimension must match the fixed operator")
        if not np.isfinite(x).all():
            raise ValueError("field must be finite")
        return x

    def correct(self, raw_field):
        """Return the minimum-norm supported representative, in float64."""
        x = self._field(raw_field)
        return x @ self.projector.T

    def compare(self, corrected_field):
        """Apply the original observation matrix to a supplied field."""
        x = self._field(corrected_field)
        return x @ self.observation_matrix.T

    def metadata(self):
        return {
            "rows": self.observation_matrix.shape[0],
            "field_dimension": len(self.support),
            "supported_coordinates": int(self.support.sum()),
            "operator_rank": self.rank,
            "rank_relative_tolerance": self.rcond,
            "rank_is_uncertainty": False,
            "probability_calibration": "not supplied",
        }
