from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "experiments" / "finalize_v49_reference_integrity.py"
spec = importlib.util.spec_from_file_location("v49_reference_repair", SCRIPT)
repair = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(repair)


def test_historical_v37_reference_uses_kappa_semantics_not_v49_tau_semantics():
    dcal = np.array([0.2, 0.8, 1.3], dtype=float)
    dseq = np.array([0.1, 0.4, 0.7], dtype=float)
    kappa = 10.0
    beta = 4.0
    got = repair.historical_v37_weights(dcal, dseq, kappa, beta)
    expected = repair.v49.v37.stable_softmax(-kappa * dcal - beta * dseq)
    tau_form = repair.v49.v37.stable_softmax(-dcal / kappa - beta * dseq)
    assert np.allclose(got, expected, atol=0, rtol=0)
    assert not np.allclose(got, tau_form)


def test_historical_v37_selection_pin_matches_committed_result():
    assert repair.EXPECTED_SELECTION == {
        "0": {"kappa": 100.0, "beta": 0.0},
        "1": {"kappa": 10.0, "beta": 16.0},
        "2": {"kappa": 10.0, "beta": 0.0},
        "3": {"kappa": 100.0, "beta": 0.5},
    }
