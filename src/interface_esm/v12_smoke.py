"""Frozen development-only optimization smoke test for the V12 adapter.

This runner is deliberately narrow. It uses a nested split made only from the
already-train-derived pool, never the original validation or final holdout. The
endpoint is native masked-residue reconstruction plus a label-blind registration
shuffle diagnostic. It is an optimization/mechanism check, not novelty evidence
and not independent biological validation.
"""
from __future__ import annotations

import argparse
import copy
from dataclasses import asdict, dataclass, replace
import json
from pathlib import Path

import torch

from .adapter import CrossInterfaceAdapter
from .data.dataset import ComplexDataset, make_loader, canonical_json, read_manifest
from .evaluation.metrics import paired_difference
from .evaluation.runner import evaluate
from .graph import InterfaceGraph
from .model import InterfaceESM, load_small_esm2
from .objectives import masked_loss
from .registration_interaction import RegistrationInteractionAdapter
from .training.trainer import backbone_digest, seed_everything

EXPECTED_PARENT = "1a12e6af4d1fb16ecafbb7d306f8baea51a8bcea1ce1e4eabb0c6c956bf6f0ae"
EXPECTED_SMOKE = "3196a8ba4f1080f3a86864770ada63a0c8b373014c434e235bbff42cc7e868a9"
EXPECTED_COUNTS = {"train": 154, "val": 74, "test": 0}


@dataclass(frozen=True)
class SmokeConfig:
    seed: int = 7
    epochs: int = 1
    batch_size: int = 4
    learning_rate: float = 0.001
    weight_decay: float = 0.01
    clip_norm: float = 1.0
    mask_fraction: float = 0.15
    mask_seed: int = 49317
    cutoff: float = 8.0
    after_layer: int = 3
    standard_hidden_dim: int = 64
    v12_hidden_dim: int = 86
    device: str = "cpu"


def _validate_manifest(path: str | Path) -> dict:
    doc = read_manifest(path)
    records = doc["payload"]["records"]
    counts = {split: sum(r["split"] == split for r in records)
              for split in ("train", "val", "test")}
    metadata = doc["payload"].get("metadata", {})
    if doc["sha256"] != EXPECTED_SMOKE:
        raise ValueError("Wrong V12 nested smoke manifest")
    if metadata.get("parent_manifest_sha256") != EXPECTED_PARENT:
        raise ValueError("Wrong V12 smoke parent")
    if counts != EXPECTED_COUNTS:
        raise ValueError("Wrong V12 smoke split counts")
    return doc


def trainable_parameters(module: torch.nn.Module) -> int:
    return sum(p.numel() for p in module.parameters() if p.requires_grad)


def registration_roll(sample):
    """Rotate target-source identities within each fixed binder geometry neighbourhood.

    The transform is label-blind. Receiver indices, edge features, edge count and
    the source-identity multiset seen by each receiver remain unchanged. For a
    neighbourhood with fewer than two edges there is no reassignment.
    """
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


def _make_arm(backbone, arm: str, config: SmokeConfig) -> InterfaceESM:
    seed_everything(config.seed)
    edge_dim = 16
    if arm == "standard":
        adapter = CrossInterfaceAdapter(backbone.embed_dim, edge_dim=edge_dim,
                                        hidden_dim=config.standard_hidden_dim,
                                        attention="gatv2")
    elif arm == "v12":
        adapter = RegistrationInteractionAdapter(backbone.embed_dim, edge_dim=edge_dim,
                                                 hidden_dim=config.v12_hidden_dim)
    else:
        raise ValueError("arm must be standard or v12")
    return InterfaceESM(backbone, adapter, after_layer=config.after_layer).to(config.device)


def _fit_one_epoch(model, train_data, config: SmokeConfig, epoch: int) -> tuple[float, int, int]:
    model.train()
    train_data.epoch = epoch
    loader = make_loader(train_data, config.batch_size, shuffle=True,
                         seed=config.seed + epoch)
    optimizer = getattr(model, "_v12_optimizer", None)
    if optimizer is None:
        optimizer = torch.optim.AdamW(model.adapter.parameters(),
                                      lr=config.learning_rate,
                                      weight_decay=config.weight_decay)
        model._v12_optimizer = optimizer
    total_loss = 0.0
    total_masks = 0
    no_grad_samples = 0
    no_grad_masks = 0
    for batch in loader:
        denominator = sum(int(s.example.mask.sum()) for s in batch)
        optimizer.zero_grad(set_to_none=True)
        for sample in batch:
            x = sample.to(config.device).example
            loss = masked_loss(model(x.binder_tokens, x.target_tokens, x.graph),
                               x.labels, x.mask)
            if not torch.isfinite(loss):
                raise FloatingPointError("Nonfinite V12 smoke training loss")
            count = int(x.mask.sum())
            term = loss * count / denominator
            # V12 is exactly constant on examples with no receiver having at
            # least two incoming interface slots. Such a term has zero
            # derivative by construction; skipping backward is mathematically
            # identical to differentiating the full batch objective.
            if term.requires_grad:
                term.backward()
            else:
                no_grad_samples += 1
                no_grad_masks += count
            total_loss += loss.item() * count
            total_masks += count
        torch.nn.utils.clip_grad_norm_(model.adapter.parameters(), config.clip_norm,
                                      error_if_nonfinite=True)
        optimizer.step()
    return total_loss / total_masks, no_grad_samples, no_grad_masks


def run(manifest: str | Path, output: str | Path, config: SmokeConfig = SmokeConfig()):
    doc = _validate_manifest(manifest)
    out = Path(output)
    if out.exists() and any(out.iterdir()):
        raise FileExistsError("V12 smoke output directory must be new/empty")
    out.mkdir(parents=True, exist_ok=True)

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
    for arm in ("standard", "v12"):
        backbone = copy.deepcopy(base_backbone)
        model = _make_arm(backbone, arm, config)
        train_data = ComplexDataset(manifest, "train", alphabet,
                                    mask_seed=config.mask_seed,
                                    mask_fraction=config.mask_fraction,
                                    cutoff=config.cutoff, geometry="ca")
        history = []
        for epoch in range(config.epochs):
            train_nll, no_grad_samples, no_grad_masks = _fit_one_epoch(
                model, train_data, config, epoch)
            current_val = evaluate(model, make_loader(val_data, config.batch_size),
                                   alphabet, device=config.device)
            history.append({"epoch": epoch + 1,
                            "train_full_vocab_nll": train_nll,
                            "validation_family_nll": current_val["family_macro"]["nll"],
                            "gate": float(model.adapter.gate.detach().cpu()),
                            "structural_zero_grad_samples": no_grad_samples,
                            "structural_zero_grad_masks": no_grad_masks})

        actual = evaluate(model, make_loader(val_data, config.batch_size),
                          alphabet, device=config.device)
        rolled = evaluate(model, make_loader(val_data, config.batch_size),
                          alphabet, device=config.device, transform=registration_roll)
        vs_base = paired_difference(actual["rows"], base_eval["rows"], seed=20261008)
        actual_vs_rolled = paired_difference(actual["rows"], rolled["rows"], seed=20261008)
        arm_results[arm] = {
            "trainable_parameters": trainable_parameters(model.adapter),
            "history": history,
            "actual": actual,
            "rolled_registration": rolled,
            "paired_vs_frozen_esm": vs_base,
            "actual_vs_rolled_registration": actual_vs_rolled,
            "registration_utility": -actual_vs_rolled["delta_nll"],
        }

    parameter_gap = (arm_results["v12"]["trainable_parameters"] -
                     arm_results["standard"]["trainable_parameters"])
    if abs(parameter_gap) > 100:
        raise AssertionError("Matched-budget V12 smoke parameter gap exceeded 100")

    standard_nll = arm_results["standard"]["actual"]["family_macro"]["nll"]
    v12_nll = arm_results["v12"]["actual"]["family_macro"]["nll"]
    standard_reg = arm_results["standard"]["registration_utility"]
    v12_reg = arm_results["v12"]["registration_utility"]
    escalation = ((v12_nll - standard_nll) <= 0.02 and
                  (v12_reg - standard_reg) >= 0.005)

    report = {
        "schema_version": 1,
        "status": "V12_OPTIMIZATION_SMOKE",
        "novelty_claim": "NONE",
        "independent_validation": False,
        "original_validation_or_final_holdout_scored": False,
        "manifest_sha256": doc["sha256"],
        "parent_manifest_sha256": EXPECTED_PARENT,
        "config": asdict(config),
        "backbone_sha256": backbone_sha,
        "base_validation": base_eval,
        "arms": arm_results,
        "matched_budget_parameter_gap_v12_minus_standard": parameter_gap,
        "v12_minus_standard_actual_family_nll": v12_nll - standard_nll,
        "v12_minus_standard_registration_utility": v12_reg - standard_reg,
        "predeclared_escalation_to_larger_dev_comparison": escalation,
        "interpretation": [
            "This nested smoke set contains only records from the previously train-derived training pool.",
            "The rolled-registration control preserves per-receiver target-source and geometry marginals and changes only their pairing.",
            "Native masked-residue reconstruction is an optimization proxy, not measured interaction utility.",
            "Passing this smoke test cannot establish architecture originality, biological benefit, or unseen-family generalization.",
        ],
    }
    (out / "result.json").write_text(canonical_json(report) + "\n", encoding="utf-8")
    (out / "config.json").write_text(canonical_json(asdict(config)) + "\n", encoding="utf-8")
    print(json.dumps({
        "standard_nll": standard_nll,
        "v12_nll": v12_nll,
        "v12_minus_standard_nll": v12_nll - standard_nll,
        "standard_registration_utility": standard_reg,
        "v12_registration_utility": v12_reg,
        "v12_minus_standard_registration_utility": v12_reg - standard_reg,
        "parameter_gap": parameter_gap,
        "escalate": escalation,
    }, indent=2, sort_keys=True))
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--seed", type=int, default=7)
    parser.add_argument("--epochs", type=int, choices=(1,), default=1)
    args = parser.parse_args()
    run(args.manifest, args.output, SmokeConfig(seed=args.seed, epochs=args.epochs))


if __name__ == "__main__":
    main()
