"""Frozen train-derived paired optimization/mechanism smoke for V18."""
from __future__ import annotations

import argparse
import copy
from dataclasses import asdict, dataclass, replace
from pathlib import Path

import torch
from torch.nn import functional as F

from .data.dataset import ComplexDataset, make_loader, canonical_json, read_manifest
from .evaluation.metrics import paired_difference
from .evaluation.runner import evaluate
from .graph import InterfaceGraph
from .model import InterfaceESM, load_small_esm2
from .objectives import masked_loss
from .odd_swap_set_residual import OddSwapSetInterfaceAdapter
from .training.trainer import backbone_digest, seed_everything

EXPECTED_PARENT = "446644d3018ddb0089e04e7c32218625a8e8eec178d049b0316e9e2b8b4fe25f"
EXPECTED_SMOKE = "cd6a83b1d2fedac1aedc71efd97e1f938690e2f6528373ed94916b079d39cc13"
EXPECTED_COUNTS = {"train": 234, "val": 58, "test": 0}
EXPECTED_PARAMS = 108_610


@dataclass(frozen=True)
class SmokeConfig:
    seed: int = 18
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
    contrast_dim: int = 64
    device: str = "cpu"


def _validate_manifest(path: str | Path) -> dict:
    doc = read_manifest(path)
    records = doc["payload"]["records"]
    counts = {split: sum(r["split"] == split for r in records)
              for split in ("train", "val", "test")}
    metadata = doc["payload"].get("metadata", {})
    if doc["sha256"] != EXPECTED_SMOKE:
        raise ValueError("Wrong V18 nested smoke manifest")
    if metadata.get("parent_manifest_sha256") != EXPECTED_PARENT:
        raise ValueError("Wrong V18 smoke parent")
    if metadata.get("source_parent_split") != "train":
        raise ValueError("V18 smoke must originate only from parent train")
    if metadata.get("parent_validation_records_used") != 0 or metadata.get("parent_test_records_used") != 0:
        raise ValueError("Protected parent split entered V18 smoke")
    if counts != EXPECTED_COUNTS:
        raise ValueError("Wrong V18 smoke split counts")
    return doc


def trainable_parameters(module: torch.nn.Module) -> int:
    return sum(p.numel() for p in module.parameters() if p.requires_grad)


def registration_roll(sample):
    x = sample.example
    graph = x.graph
    src, dst = graph.edge_index
    shifted = src.clone()
    for receiver in range(graph.n_binder):
        indices = torch.where(dst == receiver)[0]
        if indices.numel() >= 2:
            shifted[indices] = src[indices].roll(1)
    new_graph = InterfaceGraph(torch.stack((shifted, dst.clone())),
                               graph.edge_features.clone(),
                               graph.n_target, graph.n_binder)
    new_graph.validate()
    return replace(x, graph=new_graph)


def _make_arm(backbone, arm: str, config: SmokeConfig):
    seed_everything(config.seed)
    if arm not in {"linear_control", "v18"}:
        raise ValueError("arm must be linear_control or v18")
    mode = "linear_control" if arm == "linear_control" else "odd_nonlinear"
    adapter = OddSwapSetInterfaceAdapter(
        backbone.embed_dim, edge_dim=16, hidden_dim=config.hidden_dim,
        contrast_dim=config.contrast_dim, mode=mode,
    )
    model = InterfaceESM(backbone, adapter, after_layer=config.after_layer).to(config.device)
    if trainable_parameters(model.adapter) != EXPECTED_PARAMS:
        raise AssertionError("Unexpected V18 trainable parameter count")
    return model


def _fit_paired(model, train_data, config: SmokeConfig):
    model.train()
    train_data.epoch = 0
    loader = make_loader(train_data, config.batch_size, shuffle=True, seed=config.seed)
    optimizer = torch.optim.AdamW(model.adapter.parameters(), lr=config.learning_rate,
                                  weight_decay=config.weight_decay)
    total_actual = total_rolled = total_objective = 0.0
    total_masks = zero_grad_samples = zero_grad_masks = 0
    for batch in loader:
        denominator = sum(int(s.example.mask.sum()) for s in batch)
        optimizer.zero_grad(set_to_none=True)
        for sample in batch:
            moved = sample.to(config.device)
            actual = moved.example
            rolled = registration_roll(moved)
            ce_actual = masked_loss(
                model(actual.binder_tokens, actual.target_tokens, actual.graph),
                actual.labels, actual.mask,
            )
            ce_rolled = masked_loss(
                model(rolled.binder_tokens, rolled.target_tokens, rolled.graph),
                rolled.labels, rolled.mask,
            )
            objective = ce_actual + F.softplus(ce_actual - ce_rolled)
            if not torch.isfinite(objective):
                raise FloatingPointError("Nonfinite V18 paired smoke objective")
            count = int(actual.mask.sum())
            term = objective * count / denominator
            if term.requires_grad:
                term.backward()
            else:
                zero_grad_samples += 1
                zero_grad_masks += count
            total_actual += ce_actual.item() * count
            total_rolled += ce_rolled.item() * count
            total_objective += objective.item() * count
            total_masks += count
        torch.nn.utils.clip_grad_norm_(model.adapter.parameters(), config.clip_norm,
                                      error_if_nonfinite=True)
        optimizer.step()
    return {
        "train_actual_full_vocab_nll": total_actual / total_masks,
        "train_rolled_full_vocab_nll": total_rolled / total_masks,
        "train_paired_objective": total_objective / total_masks,
        "train_masks": total_masks,
        "zero_gradient_samples": zero_grad_samples,
        "zero_gradient_masks": zero_grad_masks,
    }


def run(manifest: str | Path, output: str | Path,
        config: SmokeConfig = SmokeConfig()):
    if config.epochs != 1:
        raise ValueError("Frozen V18 smoke is exactly one epoch")
    doc = _validate_manifest(manifest)
    out = Path(output)
    if out.exists() and any(out.iterdir()):
        raise FileExistsError("V18 smoke output directory must be new/empty")
    out.mkdir(parents=True, exist_ok=True)

    torch.set_num_threads(1)
    seed_everything(config.seed)
    base_backbone, alphabet = load_small_esm2()
    base_backbone = base_backbone.to(config.device).eval()
    backbone_sha = backbone_digest(base_backbone)

    val_data = ComplexDataset(manifest, "val", alphabet, mask_seed=config.mask_seed,
                              mask_fraction=config.mask_fraction, cutoff=config.cutoff,
                              geometry="ca")
    base_eval = evaluate(base_backbone, make_loader(val_data, config.batch_size),
                         alphabet, device=config.device, plain=True)

    arm_results = {}
    state_keys = None
    for arm in ("linear_control", "v18"):
        model = _make_arm(copy.deepcopy(base_backbone), arm, config)
        keys = tuple(model.adapter.state_dict().keys())
        if state_keys is None:
            state_keys = keys
        elif keys != state_keys:
            raise AssertionError("V18 candidate/control state-dict keys differ")
        train_data = ComplexDataset(manifest, "train", alphabet,
                                    mask_seed=config.mask_seed,
                                    mask_fraction=config.mask_fraction,
                                    cutoff=config.cutoff, geometry="ca")
        training = _fit_paired(model, train_data, config)
        actual = evaluate(model, make_loader(val_data, config.batch_size), alphabet,
                          device=config.device)
        rolled = evaluate(model, make_loader(val_data, config.batch_size), alphabet,
                          device=config.device, transform=registration_roll)
        vs_base = paired_difference(actual["rows"], base_eval["rows"], seed=20261009)
        actual_vs_rolled = paired_difference(actual["rows"], rolled["rows"], seed=20261009)
        arm_results[arm] = {
            "trainable_parameters": trainable_parameters(model.adapter),
            "training": training,
            "final_base_gate": float(model.adapter.base_gate.detach().cpu()),
            "final_swap_gate": float(model.adapter.swap_gate.detach().cpu()),
            "actual": actual,
            "rolled_registration": rolled,
            "paired_vs_frozen_esm": vs_base,
            "actual_vs_rolled_registration": actual_vs_rolled,
            "registration_utility": -actual_vs_rolled["delta_nll"],
        }

    if arm_results["linear_control"]["trainable_parameters"] != arm_results["v18"]["trainable_parameters"]:
        raise AssertionError("V18 candidate/control parameter counts differ")

    linear_nll = arm_results["linear_control"]["actual"]["family_macro"]["nll"]
    v18_nll = arm_results["v18"]["actual"]["family_macro"]["nll"]
    linear_u = arm_results["linear_control"]["registration_utility"]
    v18_u = arm_results["v18"]["registration_utility"]
    nll_gap = v18_nll - linear_nll
    utility_gain = v18_u - linear_u
    conditions = {
        "nll_gap_le_0p02": nll_gap <= 0.02,
        "v18_registration_utility_positive": v18_u > 0.0,
        "utility_gain_ge_0p0005": utility_gain >= 0.0005,
    }
    escalate = all(conditions.values())

    report = {
        "schema_version": 1,
        "status": "V18_NESTED_PAIRED_SMOKE",
        "novelty_claim": "NONE",
        "independent_validation": False,
        "original_validation_or_final_holdout_scored": False,
        "manifest_sha256": doc["sha256"],
        "parent_manifest_sha256": EXPECTED_PARENT,
        "config": asdict(config),
        "paired_objective": "CE_actual + softplus(CE_actual - CE_roll)",
        "backbone_sha256": backbone_sha,
        "base_validation": base_eval,
        "arms": arm_results,
        "decision_metrics": {
            "v18_minus_linear_actual_family_nll": nll_gap,
            "linear_registration_utility": linear_u,
            "v18_registration_utility": v18_u,
            "v18_minus_linear_registration_utility": utility_gain,
            "nll_threshold": 0.02,
            "registration_utility_gain_threshold": 0.0005,
        },
        "conditions": conditions,
        "escalate": escalate,
        "decision": "ARCHITECTURE_FREEZE_CANDIDATE" if escalate else "DO_NOT_ESCALATE_UNDER_FROZEN_RULE",
    }
    (out / "config.json").write_text(canonical_json(asdict(config)) + "\n")
    (out / "result.json").write_text(canonical_json(report) + "\n")
    return report


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest", required=True)
    p.add_argument("--output", required=True)
    a = p.parse_args()
    r = run(a.manifest, a.output)
    print(canonical_json({
        "decision": r["decision"],
        "conditions": r["conditions"],
        **r["decision_metrics"],
    }))


if __name__ == "__main__":
    main()
