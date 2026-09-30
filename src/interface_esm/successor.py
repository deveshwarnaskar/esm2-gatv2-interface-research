"""One bounded successor arm on the train-derived development manifest.

This is exploratory: the V1–V4 physical decoy feasibility gates failed.
Never reads the original validation or final-test splits.
"""
import argparse
from dataclasses import asdict
import hashlib
from pathlib import Path
from .data.dataset import canonical_json, read_manifest
from .training.diagnostic import DiagnosisConfig, fit


EXPECTED_PARENT = "446644d3018ddb0089e04e7c32218625a8e8eec178d049b0316e9e2b8b4fe25f"
EXPECTED_INNER = "1a12e6af4d1fb16ecafbb7d306f8baea51a8bcea1ce1e4eabb0c6c956bf6f0ae"
ARMS = ("sequence", "pose", "intra", "joint",
        "sequence_wide", "pose_wide", "intra_wide", "pose_mean")
ARM_SETTINGS = {
    "sequence": ("sequence", 64, "gatv2"),
    "pose": ("pose", 64, "gatv2"),
    "intra": ("intra", 64, "gatv2"),
    "joint": ("joint", 64, "gatv2"),
    "sequence_wide": ("sequence", 239, "gatv2"),
    "pose_wide": ("pose", 175, "gatv2"),
    "intra_wide": ("intra", 175, "gatv2"),
    "pose_mean": ("pose", 64, "mean"),
}
SEEDS = (7, 17, 27)


def run(manifest, output, arm, seed, epochs=5):
    if arm not in ARMS or seed not in SEEDS or epochs not in (1, 5):
        raise ValueError("Unregistered exploratory arm/seed/budget")
    doc = read_manifest(manifest)
    records = doc["payload"]["records"]
    counts = {s: sum(r["split"] == s for r in records) for s in ("train", "val", "test")}
    metadata = doc["payload"]["metadata"]
    if (doc["sha256"] != EXPECTED_INNER or
            metadata.get("parent_manifest_sha256") != EXPECTED_PARENT or
            counts != {"train": 228, "val": 64, "test": 0}):
        raise ValueError("Train-derived manifest is not the registered 228/64 input")
    mode, width, attention = ARM_SETTINGS[arm]
    config = DiagnosisConfig(factorized_mode=mode, factorized_attention=attention,
                             geometry="ca",
                             connectivity="8", after_layer=3,
                             learning_rate=0.001, hidden_dim=width,
                             batch_size=4, epochs=epochs, seed=seed,
                             mask_seed=49317, device="cpu")
    out = Path(output)
    last = out / "last.pt"
    result = fit(manifest, out, config, resume=last if last.exists() else None)
    protocol = dict(study="bounded_partial_factorized_successor",
                    arm=arm, seed=seed, epochs=epochs, config=asdict(config),
                    inner_manifest_sha=doc["sha256"],
                    parent_manifest_sha=EXPECTED_PARENT,
                    original_validation_or_final_test_evaluated=False,
                    wrong_pose_comparison_completed=False,
                    code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    (out / "successor_protocol.json").write_text(canonical_json(protocol)+"\n")
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--arm", choices=ARMS, required=True)
    p.add_argument("--seed", type=int, choices=SEEDS, required=True)
    p.add_argument("--epochs", type=int, choices=(1, 5), default=5)
    a = p.parse_args()
    result = run(a.manifest, a.output, a.arm, a.seed, a.epochs)
    print(canonical_json(dict(arm=a.arm, seed=a.seed, epochs=a.epochs,
                              parameters=result["parameters"],
                              development_nll=result["validation"]["family_macro"]["nll"],
                              delta_nll=result["paired_validation"]["delta_nll"],
                              ci95=result["paired_validation"]["ci95"])))


if __name__ == "__main__":
    main()
