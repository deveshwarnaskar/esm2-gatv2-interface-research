"""PURPOSE: Run an identical-example, multi-seed non-de-novo pilot.
BIOLOGICAL MEANING: Ask whether target geometry helps recover held-out native
interface residues. This does not establish affinity or generated-binder success.
INPUT: Locked manifest, output path, epoch count, seeds and ESM checkpoint.
OUTPUT: JSON metrics, paired family bootstrap intervals, configs/checkpoints.
SHAPES: Each ragged item [1,L+2] tokens; evaluated probabilities [M,20].
MATH: Compare plain ESM with mean/GAT/GATv2 at identical mask_seed=2026;
report delta NLL against the same plain-model rows, not published benchmark values.
PREREQUISITES: Train/val/test separation, ablations, paired comparisons, seeds.
SOURCES: https://github.com/facebookresearch/esm ; https://github.com/pinder-org/pinder
GATv2: https://arxiv.org/abs/2105.14491
"""
import argparse
from dataclasses import asdict
import gc
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import time
import torch
from .model import load_small_esm2
from .training.trainer import TrainConfig, train
from .data.dataset import ComplexDataset, make_loader, canonical_json, read_manifest
from .evaluation.runner import evaluate
from .evaluation.metrics import paired_difference, summarize_seeds
from .evaluation.robustness import translation_transform


def source_fingerprint():
    """Record working code, including uncommitted experiment implementation."""
    base = Path(__file__).parent
    return {str(p.relative_to(base)): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sorted(base.rglob('*.py'))}


def run(manifest, output, *, epochs=3, seeds=(7, 17, 27), device="cpu", geometry="ca"):
    output = Path(output)
    if output.exists() and any(output.iterdir()):
        raise FileExistsError("Experiment output exists; choose another directory")
    output.mkdir(parents=True, exist_ok=True)
    torch.set_num_threads(1)
    doc = read_manifest(manifest)
    backbone, alphabet = load_small_esm2()
    backbone.requires_grad_(False).eval().to(device)
    data = ComplexDataset(manifest, "test", alphabet, geometry=geometry)
    val = ComplexDataset(manifest, "val", alphabet, geometry=geometry)
    baseline = evaluate(backbone, make_loader(data), alphabet, device=device, plain=True)
    baseline_val = evaluate(backbone, make_loader(val), alphabet, device=device, plain=True)
    results = dict(manifest_sha256=doc["sha256"], purpose="bounded convenience-sample pilot",
        python=platform.python_version(), torch=str(torch.__version__), platform=platform.platform(),
        device=device, threads=1, source_sha256=source_fingerprint(), baseline=baseline,
        baseline_validation=baseline_val, runs=[])
    del backbone
    gc.collect()
    for attention in ("mean", "gat", "gatv2"):
        for seed in seeds:
            config = TrainConfig(attention=attention, seed=seed, epochs=epochs, device=device, geometry=geometry)
            start = time.perf_counter()
            model, history = train(manifest, output/f"{attention}-{seed}", config)
            train_seconds = time.perf_counter()-start
            native = evaluate(model, make_loader(data), alphabet, device=device)
            validation = evaluate(model, make_loader(val), alphabet, device=device)
            perturbations = {}
            for shift in (.5, 2., 5.):
                result = evaluate(model, make_loader(data), alphabet, device=device,
                    transform=translation_transform(data, shift))
                perturbations[str(shift)] = dict(metrics=result,
                    paired_vs_native=paired_difference(result["rows"], native["rows"]))
            all_parameters = sum(p.numel() for p in model.adapter.parameters())
            inactive = sum(p.numel() for name, p in model.adapter.named_parameters()
                           if name.split('.')[0] in {"query", "key", "edge", "score"}) if attention == "mean" else 0
            results["runs"].append(dict(config=asdict(config), history=history,
                training_wall_seconds_including_validation_and_load=train_seconds,
                adapter_parameters=all_parameters, active_adapter_parameters=all_parameters-inactive,
                test=native, validation=validation,
                paired_vs_esm2=paired_difference(native["rows"], baseline["rows"]),
                validation_paired_vs_esm2=paired_difference(validation["rows"], baseline_val["rows"]),
                controlled_translations=perturbations))
            (output/"results.json").write_text(canonical_json(results), encoding="utf-8")
            del model
            gc.collect()
    # A small convenience sample cannot unlock a confirmatory research claim.
    # Report whether validation interval is favorable, without selecting test runs.
    candidates = [r for r in results["runs"] if r["config"]["attention"] == "gatv2"]
    results["signal_gate"] = dict(
        every_seed_validation_ci_below_zero=all(r["validation_paired_vs_esm2"]["ci95"][1] < 0 for r in candidates),
        sufficient_confirmatory_evidence=False,
        reason="Small development-index convenience sample; structural-family audit and replication still required")
    results["seed_summaries"] = {mode: summarize_seeds(
        [r["test"] for r in results["runs"] if r["config"]["attention"] == mode], baseline["rows"])
        for mode in ("mean", "gat", "gatv2")}
    (output/"results.json").write_text(canonical_json(results), encoding="utf-8")
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--epochs", type=int, default=3)
    parser.add_argument("--seeds", type=int, nargs='+', default=[7, 17, 27])
    parser.add_argument("--device", default="cpu")
    parser.add_argument("--geometry", choices=["ca", "frames"], default="ca")
    args = parser.parse_args()
    run(args.manifest, args.output, epochs=args.epochs, seeds=args.seeds, device=args.device, geometry=args.geometry)


if __name__ == "__main__":
    main()
