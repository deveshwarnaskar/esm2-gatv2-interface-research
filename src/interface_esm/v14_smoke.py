"""Frozen development-only optimization/mechanism smoke for V14."""
from __future__ import annotations

import argparse
import copy
from dataclasses import asdict, dataclass, replace
from pathlib import Path

import torch

from .adapter import CrossInterfaceAdapter
from .data.dataset import ComplexDataset, make_loader, canonical_json, read_manifest
from .evaluation.metrics import paired_difference
from .evaluation.runner import evaluate
from .graph import InterfaceGraph
from .model import InterfaceESM, load_small_esm2
from .objectives import masked_loss
from .training.trainer import backbone_digest, seed_everything
from .triadic_logits import TriadicRegistrationLogitAdapter, TriadicLogitESM

EXPECTED_PARENT = "446644d3018ddb0089e04e7c32218625a8e8eec178d049b0316e9e2b8b4fe25f"
EXPECTED_SMOKE = "cd6a83b1d2fedac1aedc71efd97e1f938690e2f6528373ed94916b079d39cc13"
EXPECTED_COUNTS = {"train": 234, "val": 58, "test": 0}


@dataclass(frozen=True)
class SmokeConfig:
    seed: int = 14
    epochs: int = 1
    batch_size: int = 4
    learning_rate: float = 0.001
    weight_decay: float = 0.01
    clip_norm: float = 1.0
    mask_fraction: float = 0.15
    mask_seed: int = 49317
    cutoff: float = 8.0
    repr_layer: int = 3
    standard_hidden_dim: int = 64
    v14_hidden_dim: int = 86
    device: str = "cpu"


def _validate_manifest(path: str | Path) -> dict:
    doc = read_manifest(path)
    records = doc["payload"]["records"]
    counts = {split: sum(r["split"] == split for r in records)
              for split in ("train", "val", "test")}
    metadata = doc["payload"].get("metadata", {})
    if doc["sha256"] != EXPECTED_SMOKE:
        raise ValueError("Wrong V14 nested smoke manifest")
    if metadata.get("parent_manifest_sha256") != EXPECTED_PARENT:
        raise ValueError("Wrong V14 smoke parent")
    if metadata.get("source_parent_split") != "train":
        raise ValueError("V14 smoke must originate only from parent train")
    if metadata.get("parent_validation_records_used") != 0 or metadata.get("parent_test_records_used") != 0:
        raise ValueError("Protected parent split entered V14 smoke")
    if counts != EXPECTED_COUNTS:
        raise ValueError("Wrong V14 smoke split counts")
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
    edge_dim = 16
    if arm == "standard":
        adapter = CrossInterfaceAdapter(backbone.embed_dim, edge_dim=edge_dim,
                                        hidden_dim=config.standard_hidden_dim,
                                        attention="gatv2")
        return InterfaceESM(backbone, adapter, after_layer=config.repr_layer).to(config.device)
    if arm == "v14":
        adapter = TriadicRegistrationLogitAdapter(
            backbone.embed_dim, edge_dim=edge_dim, hidden_dim=config.v14_hidden_dim
        )
        return TriadicLogitESM(backbone, adapter, repr_layer=config.repr_layer).to(config.device)
    raise ValueError("arm must be standard or v14")


def _fit_one_epoch(model, train_data, config: SmokeConfig, epoch: int):
    model.train()
    train_data.epoch = epoch
    loader = make_loader(train_data, config.batch_size, shuffle=True,
                         seed=config.seed + epoch)
    optimizer = torch.optim.AdamW(model.adapter.parameters(),
                                  lr=config.learning_rate,
                                  weight_decay=config.weight_decay)
    total_loss = 0.0
    total_masks = 0
    zero_grad_samples = 0
    zero_grad_masks = 0
    for batch in loader:
        denominator = sum(int(s.example.mask.sum()) for s in batch)
        optimizer.zero_grad(set_to_none=True)
        for sample in batch:
            x = sample.to(config.device).example
            loss = masked_loss(model(x.binder_tokens, x.target_tokens, x.graph),
                               x.labels, x.mask)
            if not torch.isfinite(loss):
                raise FloatingPointError("Nonfinite V14 smoke training loss")
            count = int(x.mask.sum())
            term = loss * count / denominator
            if term.requires_grad:
                term.backward()
            else:
                zero_grad_samples += 1
                zero_grad_masks += count
            total_loss += loss.item() * count
            total_masks += count
        torch.nn.utils.clip_grad_norm_(model.adapter.parameters(), config.clip_norm,
                                      error_if_nonfinite=True)
        optimizer.step()
    return {
        "train_full_vocab_nll": total_loss / total_masks,
        "zero_gradient_samples": zero_grad_samples,
        "zero_gradient_masks": zero_grad_masks,
    }


def run(manifest: str | Path, output: str | Path,
        config: SmokeConfig = SmokeConfig()):
    if config.epochs != 1:
        raise ValueError("Frozen V14 smoke is exactly one epoch")
    doc = _validate_manifest(manifest)
    out = Path(output)
    if out.exists() and any(out.iterdir()):
        raise FileExistsError("V14 smoke output directory must be new/empty")
    out.mkdir(parents=True, exist_ok=True)

    torch.set_num_threads(1)
    seed_everything(config.seed)
    base_backbone, alphabet = load_small_esm2()
    base_backbone = base_backbone.to(config.device).eval()
    backbone_sha = backbone_digest(base_backbone)

    val_data = ComplexDataset(manifest, "val", alphabet,
                              mask_seed=config.mask_seed,
                              mask_fraction=config.mask_fraction,
                              cutoff=config.cutoff, geometry="ca")
    base_eval = evaluate(base_backbone, make_loader(val_data, config.batch_size),
                         alphabet, device=config.device, plain=True)

    arm_results = {}
    for arm in ("standard", "v14"):
        backbone = copy.deepcopy(base_backbone)
        model = _make_arm(backbone, arm, config)
        train_data = ComplexDataset(manifest, "train", alphabet,
                                    mask_seed=config.mask_seed,
                                    mask_fraction=config.mask_fraction,
                                    cutoff=config.cutoff, geometry="ca")
        training = _fit_one_epoch(model, train_data, config, 0)
        actual = evaluate(model, make_loader(val_data, config.batch_size),
                          alphabet, device=config.device)
        rolled = evaluate(model, make_loader(val_data, config.batch_size),
                          alphabet, device=config.device, transform=registration_roll)
        vs_base = paired_difference(actual["rows"], base_eval["rows"], seed=20261008)
        actual_vs_rolled = paired_difference(actual["rows"], rolled["rows"], seed=20261008)
        arm_results[arm] = {
            "trainable_parameters": trainable_parameters(model.adapter),
            "training": training,
            "final_gate": float(model.adapter.gate.detach().cpu()),
            "actual": actual,
            "rolled_registration": rolled,
            "paired_vs_frozen_esm": vs_base,
            "actual_vs_rolled_registration": actual_vs_rolled,
            "registration_utility": -actual_vs_rolled["delta_nll"],
        }

    parameter_gap = (arm_results["v14"]["trainable_parameters"] -
                     arm_results["standard"]["trainable_parameters"])
    if abs(parameter_gap) > 100:
        raise AssertionError("Matched-budget V14 smoke parameter gap exceeded 100")

    standard_nll = arm_results["standard"]["actual"]["family_macro"]["nll"]
    v14_nll = arm_results["v14"]["actual"]["family_macro"]["nll"]
    standard_reg = arm_results["standard"]["registration_utility"]
    v14_reg = arm_results["v14"]["registration_utility"]
    nll_gap = v14_nll - standard_nll
    utility_gain = v14_reg - standard_reg
    escalation = nll_gap <= 0.02 and utility_gain >= 0.005

    report = {
        "schema_version": 1,
        "status": "V14_OPTIMIZATION_SMOKE",
        "novelty_claim": "NONE",
        "independent_validation": False,
        "original_validation_or_final_holdout_scored": False,
        "manifest_sha256": doc["sha256"],
        "parent_manifest_sha256": EXPECTED_PARENT,
        "config": asdict(config),
        "backbone_sha256": backbone_sha,
        "base_validation": base_eval,
        "arms": arm_results,
        "parameter_gap_v14_minus_standard": parameter_gap,
        "decision_metrics": {
            "v14_minus_standard_actual_family_nll": nll_gap,
            "v14_minus_standard_registration_utility": utility_gain,
            "nll_threshold": 0.02,
            "registration_utility_threshold": 0.005,
        },
        "escalate": escalation,
        "decision": "ESCALATE" if escalation else "DO_NOT_ESCALATE_UNDER_FROZEN_RULE",
    }
    (out / "config.json").write_text(canonical_json(asdict(config)) + "\n")
    (out / "result.json").write_text(canonical_json(report) + "\n")
    return report


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest", required=True)
    p.add_argument("--output", required=True)
    a = p.parse_args()
    result = run(a.manifest, a.output)
    print(canonical_json({
        "decision": result["decision"],
        "nll_gap": result["decision_metrics"]["v14_minus_standard_actual_family_nll"],
        "registration_utility_gain": result["decision_metrics"]["v14_minus_standard_registration_utility"],
        "standard_nll": result["arms"]["standard"]["actual"]["family_macro"]["nll"],
        "v14_nll": result["arms"]["v14"]["actual"]["family_macro"]["nll"],
        "standard_registration_utility": result["arms"]["standard"]["registration_utility"],
        "v14_registration_utility": result["arms"]["v14"]["registration_utility"],
    }))


if __name__ == "__main__":
    main()
