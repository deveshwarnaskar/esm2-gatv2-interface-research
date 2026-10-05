"""Registered exploratory target-sequence plus binder-fold successor.

No pose branch or original validation/final-test record is read. The result is
adaptive to the prior 228/64 development study, never independent confirmation.
"""
import argparse
from dataclasses import asdict
import hashlib
from pathlib import Path

from .data.dataset import canonical_json, read_manifest
from .successor import EXPECTED_INNER, EXPECTED_PARENT, SEEDS
from .training.diagnostic import DiagnosisConfig, fit


ARM = "fold_sequence_101"
WIDTH = 101


def run(manifest, output, seed):
    if seed not in SEEDS:
        raise ValueError("Unregistered successor seed")
    doc = read_manifest(manifest)
    counts = {s: sum(r["split"] == s for r in doc["payload"]["records"])
              for s in ("train", "val", "test")}
    if (doc["sha256"] != EXPECTED_INNER or
            doc["payload"]["metadata"].get("parent_manifest_sha256") != EXPECTED_PARENT or
            counts != {"train": 228, "val": 64, "test": 0}):
        raise ValueError("Wrong train-derived development manifest")
    config = DiagnosisConfig(factorized_mode="fold_sequence", geometry="ca",
                             connectivity="8", after_layer=3, hidden_dim=WIDTH,
                             learning_rate=0.001, batch_size=4, epochs=5,
                             mask_seed=49317, seed=seed, device="cpu")
    out = Path(output)
    last = out / "last.pt"
    report = fit(manifest, out, config, resume=last if last.exists() else None)
    if report["parameters"] != 229575 or report["test_evaluated"]:
        raise ValueError("Successor capacity or holdout invariant failed")
    (out / "successor_protocol.json").write_text(canonical_json(dict(
        study="adaptive_fold_plus_sequence_ablation", arm=ARM, seed=seed,
        inner_manifest_sha=EXPECTED_INNER, parent_manifest_sha=EXPECTED_PARENT,
        config=asdict(config), original_validation_or_final_test_evaluated=False,
        matched_wrong_pose_completed=False,
        code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()))+"\n")
    return report


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--seed", type=int, choices=SEEDS, required=True)
    a = p.parse_args()
    result = run(a.manifest, a.output, a.seed)
    print(canonical_json(dict(arm=ARM, seed=a.seed,
                              nll=result["validation"]["family_macro"]["nll"],
                              delta=result["paired_validation"]["delta_nll"],
                              ci95=result["paired_validation"]["ci95"])))


if __name__ == "__main__":
    main()
