"""Frozen one-seed paired mechanism smoke for V18 versus its exact-capacity linear control."""
from __future__ import annotations

import argparse
import copy
from dataclasses import asdict, dataclass, replace
from pathlib import Path

import torch
from torch.nn import functional as F

from .data.dataset import ComplexDataset, canonical_json, make_loader, read_manifest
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
    repr_layer: int = 3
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
    if arm == "linear_control":
        mode = "linear_control"
    elif arm == "v18":
        mode = "odd_nonlinear"
    else:
        raise ValueError("arm must be linear_control or v18")
    adapter = OddSwapSetInterfaceAdapter(
        backbone.embed_dim, edge_dim=16, hidden_dim=config.hidden_dim,
        contrast_dim=config.contrast_dim, mode=mode,
    )
    return InterfaceESM(backbone, adapter, after_layer=config.repr_layer).to(config.device)


def _fit_paired(model, train_data, config: SmokeConfig):
    model.train()
    train_data.epoch = 0
    loader = make_loader(train_data, config.batch_size, shuffle=True, seed=config.seed)
    optimizer = torch.optim.AdamW(model.adapter.parameters(), lr=config.learning_rate,
                                  weight_decay=config.weight_decay)
    total_actual = 0.0
    total_roll = 0.0
    total_objective = 0.0
    total_masks = 0
    for batch in loader:
        denominator = sum(int(s.example.mask.sum()) for s in batch)
        optimizer.zero_grad(set_to_none=True)
        for sample in batch:
            moved = sample.to(config.device)
            actual = moved.example
            rolled = registration_roll(moved)
            actual_logits = model(actual.binder_tokens, actual.target_tokens, actual.graph)
            rolled_logits = model(rolled.binder_tokens, rolled.target_tokens, rolled.graph)
            ce_actual = masked_loss(actual_logits, actual.labels, actual.mask)
            ce_roll = masked_loss(rolled_logits, rolled.labels, rolled.mask)
            objective = ce_actual + F.softplus(ce_actual - ce_roll)
            if not torch.isfinite(objective):
                raise FloatingPointError("Nonfinite V18 paired objective")
            count = int(actual.mask.sum())
            (objective * count / denominator).backward()
            total_actual += ce_actual.item() * count
            total_roll += ce_roll.item() * count
            total_objective += objective.item() * count
            total_masks += count
        torch.nn.utils.clip_grad_norm_(model.adapter.parameters(), config.clip_norm,
                                      error_if_nonfinite=True)
        optimizer.step()
    return {
        "train_actual_full_vocab_nll": total_actual / total_masks,
        "train_rolled_full_vocab_nll": total_roll / total_masks,
        "train_paired_objective": total_objective / total_masks,
        "train_masks": total_masks,
    }


def run(manifest: str | Path, output: str | Path, config: SmokeConfig = SmokeConfig()):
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

    arms = {}
    reference_keys = None
    reference_params = None
    for arm in ("linear_control", "v18"):
        model = _make_arm(copy.deepcopy(base_backbone), arm, config)
        keys = tuple(model.adapter.state_dict().keys())
        params = trainable_parameters(model.adapter)
        if reference_keys is None:
            reference_keys, reference_params = keys, params
        elif keys != reference_keys or params != reference_params:
            raise AssertionError("V18 candidate/control are not parameter-identical")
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
        actual_vs_roll = paired_difference(actual["rows"], rolled["rows"], seed=20261009)
        arms[arm] = {
            "trainable_parameters": params,
            "training": training,
            "final_base_gate": float(model.adapter.base_gate.detach().cpu()),
            "final_swap_gate": float(model.adapter.swap_gate.detach().cpu()),
            "actual": actual,
            "rolled_registration": rolled,
            "paired_vs_frozen_esm": vs_base,
            "actual_vs_rolled_registration": actual_vs_roll,
            "registration_utility": -actual_vs_roll["delta_nll"],
        }

    control_nll = arms["linear_control"]["actual"]["family_macro"]["nll"]
    v18_nll = arms["v18"]["actual"]["family_macro"]["nll"]
    control_u = arms["linear_control"]["registration_utility"]
    v18_u = arms["v18"]["registration_utility"]
    nll_gap = v18_nll - control_nll
    utility_gain = v18_u - control_u
    escalate = nll_gap <= 0.02 and v18_u > 0.0 and utility_gain >= 0.005

    report = {
        "schema_version": 1,
        "status": "V18_PAIRED_MECHANISM_SMOKE",
        "novelty_claim": "NONE",
        "independent_validation": False,
        "original_validation_or_final_holdout_scored": False,
        "manifest_sha256": doc["sha256"],
        "parent_manifest_sha256": EXPECTED_PARENT,
        "config": asdict(config),
        "paired_objective": "CE_actual + softplus(CE_actual - CE_roll)",
        "backbone_sha256": backbone_sha,
        "base_validation": base_eval,
        "arms": arms,
        "decision_metrics": {
            "v18_minus_linear_control_actual_family_nll": nll_gap,
            "v18_registration_utility": v18_u,
            "linear_control_registration_utility": control_u,
            "v18_minus_linear_control_registration_utility": utility_gain,
            "nll_threshold": 0.02,
            "registration_utility_threshold": 0.005,
        },
        "escalate": escalate,
        "decision": "ESCALATE" if escalate else "DO_NOT_ESCALATE_UNDER_FROZEN_RULE",
    }
    (out / "config.json").write_text(canonical_json(asdict(config)) + "\n", encoding="utf-8")
    (out / "result.json").write_text(canonical_json(report) + "\n", encoding="utf-8")
    print(canonical_json({
        "decision": report["decision"],
        "nll_gap": nll_gap,
        "linear_control_registration_utility": control_u,
        "v18_registration_utility": v18_u,
        "registration_utility_gain": utility_gain,
        "trainable_parameters_each": reference_params,
    }))
    return report


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest", required=True)
    p.add_argument("--output", required=True)
    args = p.parse_args()
    run(args.manifest, args.output)


if __name__ == "__main__":
    main()
