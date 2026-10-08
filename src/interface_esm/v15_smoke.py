"""Frozen train-derived smoke for V15 interaction-purified attention."""
from __future__ import annotations

import argparse
import copy
from dataclasses import asdict, dataclass, replace
import hashlib
from pathlib import Path

import torch

from .data.dataset import ComplexDataset, make_loader, canonical_json, read_manifest
from .evaluation.metrics import paired_difference
from .evaluation.runner import evaluate
from .graph import InterfaceGraph
from .interaction_purified_attention import InteractionPurifiedAttentionAdapter
from .model import InterfaceESM, load_small_esm2
from .objectives import masked_loss
from .training.trainer import backbone_digest, seed_everything

EXPECTED_PARENT = "446644d3018ddb0089e04e7c32218625a8e8eec178d049b0316e9e2b8b4fe25f"
EXPECTED_SMOKE = "1de60bcc10cf83473d191036e1fd106f4c3a2053e7e83c18972a1c9fd28efc53"
EXPECTED_COUNTS = {"train": 229, "val": 63, "test": 0}
EXPECTED_PARAMS = 84_033
MIN_ELIGIBLE_MASKS = 25


@dataclass(frozen=True)
class SmokeConfig:
    seed: int = 15
    epochs: int = 1
    batch_size: int = 4
    learning_rate: float = 0.001
    weight_decay: float = 0.01
    clip_norm: float = 1.0
    mask_fraction: float = 0.15
    mask_seed: int = 49317
    cutoff: float = 8.0
    after_layer: int = 3
    hidden_dim: int = 64
    device: str = "cpu"


def _validate_manifest(path: str | Path) -> dict:
    doc = read_manifest(path)
    records = doc["payload"]["records"]
    counts = {
        split: sum(r["split"] == split for r in records)
        for split in ("train", "val", "test")
    }
    if doc["sha256"] != EXPECTED_SMOKE:
        raise ValueError("Wrong V15 smoke manifest")
    if doc["payload"].get("metadata", {}).get("parent_manifest_sha256") != EXPECTED_PARENT:
        raise ValueError("Wrong V15 smoke parent")
    if counts != EXPECTED_COUNTS:
        raise ValueError(f"Wrong V15 smoke split counts: {counts}")
    return doc


def trainable_parameters(module: torch.nn.Module) -> int:
    return sum(p.numel() for p in module.parameters() if p.requires_grad)


def module_digest(module: torch.nn.Module) -> str:
    h = hashlib.sha256()
    for name, value in sorted(module.state_dict().items()):
        h.update(name.encode())
        h.update(value.detach().cpu().contiguous().numpy().tobytes())
    return h.hexdigest()


def registration_roll(sample):
    x = sample.example
    graph = x.graph
    src, dst = graph.edge_index
    shifted = src.clone()
    for receiver in range(graph.n_binder):
        indices = torch.where(dst == receiver)[0]
        if indices.numel() >= 2:
            shifted[indices] = src[indices].roll(1)
    new_graph = InterfaceGraph(
        torch.stack((shifted, dst.clone())),
        graph.edge_features.clone(),
        graph.n_target,
        graph.n_binder,
    )
    new_graph.validate()
    return replace(x, graph=new_graph)


def registration_coverage(dataset: ComplexDataset) -> dict:
    total_masks = 0
    eligible_masks = 0
    eligible_examples = 0
    for index in range(len(dataset)):
        x = dataset[index].example
        _, dst = x.graph.edge_index
        degrees = torch.bincount(dst, minlength=x.graph.n_binder)
        masked = x.mask.bool()
        eligible = masked & (degrees >= 2)
        total_masks += int(masked.sum())
        eligible_masks += int(eligible.sum())
        eligible_examples += int(bool(eligible.any()))
    return {
        "total_masked_residues": total_masks,
        "eligible_masked_residues": eligible_masks,
        "examples_with_eligible_mask": eligible_examples,
        "minimum_required_eligible_masked_residues": MIN_ELIGIBLE_MASKS,
    }


def _make_arm(backbone, arm: str, config: SmokeConfig) -> InterfaceESM:
    seed_everything(config.seed)
    if arm not in {"raw", "centered"}:
        raise ValueError("arm must be raw or centered")
    mode = "raw" if arm == "raw" else "interaction_centered"
    adapter = InteractionPurifiedAttentionAdapter(
        backbone.embed_dim,
        edge_dim=16,
        hidden_dim=config.hidden_dim,
        mode=mode,
    )
    if trainable_parameters(adapter) != EXPECTED_PARAMS:
        raise AssertionError("Unexpected V15 trainable parameter count")
    return InterfaceESM(backbone, adapter, after_layer=config.after_layer).to(config.device)


def _fit_one_epoch(model, train_data, config: SmokeConfig):
    model.train()
    train_data.epoch = 0
    loader = make_loader(train_data, config.batch_size, shuffle=True, seed=config.seed)
    optimizer = torch.optim.AdamW(
        model.adapter.parameters(),
        lr=config.learning_rate,
        weight_decay=config.weight_decay,
    )
    total_loss = 0.0
    total_masks = 0
    for batch in loader:
        denominator = sum(int(s.example.mask.sum()) for s in batch)
        optimizer.zero_grad(set_to_none=True)
        for sample in batch:
            x = sample.to(config.device).example
            loss = masked_loss(
                model(x.binder_tokens, x.target_tokens, x.graph), x.labels, x.mask
            )
            if not torch.isfinite(loss):
                raise FloatingPointError("Nonfinite V15 smoke training loss")
            count = int(x.mask.sum())
            (loss * count / denominator).backward()
            total_loss += loss.item() * count
            total_masks += count
        torch.nn.utils.clip_grad_norm_(
            model.adapter.parameters(), config.clip_norm, error_if_nonfinite=True
        )
        optimizer.step()
    return total_loss / total_masks


def run(manifest: str | Path, output: str | Path, config: SmokeConfig = SmokeConfig()):
    if config.epochs != 1:
        raise ValueError("Frozen V15 smoke is exactly one epoch")
    doc = _validate_manifest(manifest)
    out = Path(output)
    if out.exists() and any(out.iterdir()):
        raise FileExistsError("V15 smoke output directory must be new/empty")
    out.mkdir(parents=True, exist_ok=True)

    torch.set_num_threads(1)
    seed_everything(config.seed)
    base_backbone, alphabet = load_small_esm2()
    base_backbone = base_backbone.to(config.device).eval()
    backbone_sha = backbone_digest(base_backbone)

    val_data = ComplexDataset(
        manifest,
        "val",
        alphabet,
        mask_seed=config.mask_seed,
        mask_fraction=config.mask_fraction,
        cutoff=config.cutoff,
        geometry="ca",
    )
    coverage = registration_coverage(val_data)
    if coverage["eligible_masked_residues"] < MIN_ELIGIBLE_MASKS:
        raise RuntimeError("V15 registration-eligible mask coverage gate failed")

    base_eval = evaluate(
        base_backbone,
        make_loader(val_data, config.batch_size),
        alphabet,
        device=config.device,
        plain=True,
    )

    # Construct both before fitting to prove identical initialization.
    raw_init = _make_arm(copy.deepcopy(base_backbone), "raw", config)
    centered_init = _make_arm(copy.deepcopy(base_backbone), "centered", config)
    raw_digest = module_digest(raw_init.adapter)
    centered_digest = module_digest(centered_init.adapter)
    if raw_digest != centered_digest:
        raise AssertionError("V15 arms did not start from identical parameters")

    arm_results = {}
    for arm, model in (("raw", raw_init), ("centered", centered_init)):
        train_data = ComplexDataset(
            manifest,
            "train",
            alphabet,
            mask_seed=config.mask_seed,
            mask_fraction=config.mask_fraction,
            cutoff=config.cutoff,
            geometry="ca",
        )
        train_nll = _fit_one_epoch(model, train_data, config)
        actual = evaluate(
            model,
            make_loader(val_data, config.batch_size),
            alphabet,
            device=config.device,
        )
        rolled = evaluate(
            model,
            make_loader(val_data, config.batch_size),
            alphabet,
            device=config.device,
            transform=registration_roll,
        )
        vs_base = paired_difference(actual["rows"], base_eval["rows"], seed=20261008)
        actual_vs_rolled = paired_difference(
            actual["rows"], rolled["rows"], seed=20261008
        )
        arm_results[arm] = {
            "trainable_parameters": trainable_parameters(model.adapter),
            "initial_adapter_digest": raw_digest,
            "train_full_vocab_nll": train_nll,
            "final_gate": float(model.adapter.gate.detach().cpu()),
            "actual": actual,
            "rolled_registration": rolled,
            "paired_vs_frozen_esm": vs_base,
            "actual_vs_rolled_registration": actual_vs_rolled,
            "registration_utility": -actual_vs_rolled["delta_nll"],
        }

    raw_nll = arm_results["raw"]["actual"]["family_macro"]["nll"]
    centered_nll = arm_results["centered"]["actual"]["family_macro"]["nll"]
    raw_utility = arm_results["raw"]["registration_utility"]
    centered_utility = arm_results["centered"]["registration_utility"]
    nll_gap = centered_nll - raw_nll
    utility_gain = centered_utility - raw_utility
    escalate = nll_gap <= 0.02 and centered_utility > 0 and utility_gain > 0

    report = {
        "schema_version": 1,
        "status": "V15_INTERACTION_PURIFIED_ATTENTION_SMOKE",
        "novelty_claim": "NONE",
        "independent_validation": False,
        "original_validation_or_final_holdout_scored": False,
        "manifest_sha256": doc["sha256"],
        "parent_manifest_sha256": EXPECTED_PARENT,
        "config": asdict(config),
        "backbone_sha256": backbone_sha,
        "registration_coverage": coverage,
        "base_validation": base_eval,
        "arms": arm_results,
        "decision_metrics": {
            "centered_minus_raw_actual_family_nll": nll_gap,
            "raw_registration_utility": raw_utility,
            "centered_registration_utility": centered_utility,
            "centered_minus_raw_registration_utility": utility_gain,
            "nll_maximum": 0.02,
            "requires_centered_utility_positive": True,
            "requires_utility_gain_positive": True,
        },
        "escalate": escalate,
        "decision": "ESCALATE" if escalate else "TERMINATE_V15_AS_LEADING_CANDIDATE",
    }
    (out / "config.json").write_text(canonical_json(asdict(config)) + "\n")
    (out / "result.json").write_text(canonical_json(report) + "\n")
    print(
        canonical_json(
            {
                "decision": report["decision"],
                "nll_gap": nll_gap,
                "raw_registration_utility": raw_utility,
                "centered_registration_utility": centered_utility,
                "utility_gain": utility_gain,
                "coverage": coverage,
            }
        )
    )
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    run(args.manifest, args.output)


if __name__ == "__main__":
    main()
