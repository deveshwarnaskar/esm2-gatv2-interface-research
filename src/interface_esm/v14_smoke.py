"""Frozen train-derived optimization smoke test for the V14 local-swap head.

This is a cheap engineering/mechanism escalation screen. It uses only a nested
split of historical training material and never opens original validation,
final holdout, or the sealed V8 confirmation. It cannot establish novelty or
independent biological benefit.
"""
from __future__ import annotations

import argparse
import copy
from dataclasses import asdict, dataclass, replace
import hashlib
import json
from pathlib import Path

import torch

from .data.dataset import ComplexDataset, make_loader, canonical_json, read_manifest
from .evaluation.metrics import paired_difference
from .evaluation.runner import evaluate
from .graph import InterfaceGraph
from .local_swap_registration import LocalSwapInterfaceESM, LocalSwapRegistrationHead
from .model import load_small_esm2
from .objectives import masked_loss
from .training.trainer import backbone_digest, seed_everything

EXPECTED_PARENT = "1a12e6af4d1fb16ecafbb7d306f8baea51a8bcea1ce1e4eabb0c6c956bf6f0ae"
EXPECTED_SMOKE = "3196a8ba4f1080f3a86864770ada63a0c8b373014c434e235bbff42cc7e868a9"
EXPECTED_COUNTS = {"train": 154, "val": 74, "test": 0}
EXPECTED_PARAMS = 83_825
MIN_ELIGIBLE_MASKS = 25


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
    hidden_dim: int = 124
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
    if counts != EXPECTED_COUNTS:
        raise ValueError("Wrong V14 smoke split counts")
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
    """Rotate target-source identities within each fixed receiver neighbourhood."""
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


def registration_coverage(dataset: ComplexDataset) -> dict:
    total_masks = eligible_masks = eligible_examples = 0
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
        "coverage_gate_pass": eligible_masks >= MIN_ELIGIBLE_MASKS,
    }


def _make_arm(backbone, mode: str, config: SmokeConfig) -> LocalSwapInterfaceESM:
    seed_everything(config.seed)
    head = LocalSwapRegistrationHead(
        backbone.embed_dim, edge_dim=16, hidden_dim=config.hidden_dim, mode=mode
    )
    model = LocalSwapInterfaceESM(backbone, head, after_layer=config.after_layer)
    return model.to(config.device)


def _fit_one_epoch(model, train_data, config: SmokeConfig, epoch: int) -> tuple[float, int, int]:
    model.train()
    train_data.epoch = epoch
    loader = make_loader(train_data, config.batch_size, shuffle=True,
                         seed=config.seed + epoch)
    optimizer = getattr(model, "_v14_optimizer", None)
    if optimizer is None:
        optimizer = torch.optim.AdamW(model.head.parameters(), lr=config.learning_rate,
                                      weight_decay=config.weight_decay)
        model._v14_optimizer = optimizer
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
                raise FloatingPointError("Nonfinite V14 smoke training loss")
            count = int(x.mask.sum())
            term = loss * count / denominator
            if term.requires_grad:
                term.backward()
            else:
                no_grad_samples += 1
                no_grad_masks += count
            total_loss += loss.item() * count
            total_masks += count
        torch.nn.utils.clip_grad_norm_(model.head.parameters(), config.clip_norm,
                                      error_if_nonfinite=True)
        optimizer.step()
    return total_loss / total_masks, no_grad_samples, no_grad_masks


def run(manifest: str | Path, output: str | Path,
        config: SmokeConfig = SmokeConfig()) -> dict:
    doc = _validate_manifest(manifest)
    out = Path(output)
    if out.exists() and any(out.iterdir()):
        raise FileExistsError("V14 smoke output directory must be new/empty")

    seed_everything(config.seed)
    base_backbone, alphabet = load_small_esm2()
    base_backbone = base_backbone.to(config.device).eval()
    backbone_sha = backbone_digest(base_backbone)

    val_data = ComplexDataset(manifest, "val", alphabet,
                              mask_seed=config.mask_seed,
                              mask_fraction=config.mask_fraction,
                              cutoff=config.cutoff, geometry="ca")
    coverage = registration_coverage(val_data)
    if not coverage["coverage_gate_pass"]:
        raise RuntimeError(f"V14 registration coverage gate failed: {coverage}")

    out.mkdir(parents=True, exist_ok=True)
    base_eval = evaluate(base_backbone, make_loader(val_data, config.batch_size),
                         alphabet, device=config.device, plain=True)

    arm_results = {}
    initialization = {}
    parameter_names = {}
    for mode in ("actual", "local_swap"):
        backbone = copy.deepcopy(base_backbone)
        model = _make_arm(backbone, mode, config)
        count = trainable_parameters(model.head)
        if count != EXPECTED_PARAMS:
            raise AssertionError(f"Unexpected V14 head parameter count: {count}")
        initialization[mode] = module_digest(model.head)
        parameter_names[mode] = sorted(name for name, _ in model.head.named_parameters())
        if mode == "local_swap":
            if initialization[mode] != initialization["actual"]:
                raise AssertionError("V14 arms did not start from identical parameter bytes")
            if parameter_names[mode] != parameter_names["actual"]:
                raise AssertionError("V14 arms do not have identical parameter names")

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
            history.append({
                "epoch": epoch + 1,
                "train_full_vocab_nll": train_nll,
                "validation_family_nll": current_val["family_macro"]["nll"],
                "gate": float(model.head.gate.detach().cpu()),
                "structural_zero_grad_samples": no_grad_samples,
                "structural_zero_grad_masks": no_grad_masks,
            })

        actual = evaluate(model, make_loader(val_data, config.batch_size),
                          alphabet, device=config.device)
        rolled = evaluate(model, make_loader(val_data, config.batch_size),
                          alphabet, device=config.device, transform=registration_roll)
        vs_base = paired_difference(actual["rows"], base_eval["rows"], seed=20261008)
        actual_vs_rolled = paired_difference(actual["rows"], rolled["rows"], seed=20261008)
        arm_results[mode] = {
            "trainable_parameters": count,
            "initial_parameter_digest": initialization[mode],
            "history": history,
            "actual": actual,
            "rolled_registration": rolled,
            "paired_vs_frozen_esm": vs_base,
            "actual_vs_rolled_registration": actual_vs_rolled,
            "registration_utility": -actual_vs_rolled["delta_nll"],
        }

    actual_nll = arm_results["actual"]["actual"]["family_macro"]["nll"]
    local_nll = arm_results["local_swap"]["actual"]["family_macro"]["nll"]
    actual_reg = arm_results["actual"]["registration_utility"]
    local_reg = arm_results["local_swap"]["registration_utility"]
    conditions = {
        "nll_not_materially_worse": (local_nll - actual_nll) <= 0.02,
        "local_swap_registration_utility_positive": local_reg > 0.0,
        "local_swap_registration_utility_exceeds_actual_arm": (local_reg - actual_reg) > 0.0,
    }
    escalation = all(conditions.values())

    report = {
        "schema_version": 1,
        "status": "V14_LOCAL_SWAP_OPTIMIZATION_SMOKE",
        "novelty_claim": "NONE",
        "independent_validation": False,
        "original_validation_or_final_holdout_scored": False,
        "v8_confirmation_scored": False,
        "manifest_sha256": doc["sha256"],
        "parent_manifest_sha256": EXPECTED_PARENT,
        "config": asdict(config),
        "backbone_sha256": backbone_sha,
        "coverage": coverage,
        "base_validation": base_eval,
        "arms": arm_results,
        "parameter_counts_identical": (
            arm_results["actual"]["trainable_parameters"]
            == arm_results["local_swap"]["trainable_parameters"]
        ),
        "initial_parameter_digests_identical": initialization["actual"] == initialization["local_swap"],
        "local_swap_minus_actual_family_nll": local_nll - actual_nll,
        "local_swap_minus_actual_registration_utility": local_reg - actual_reg,
        "predeclared_conditions": conditions,
        "predeclared_escalation_to_multiseed_development": escalation,
        "interpretation": [
            "This screen contains only a nested split of previously train-derived training material.",
            "The actual and local_swap arms have identical trainable parameters and initialization bytes.",
            "The rolled control preserves each receiver's target-source and geometry marginals and changes only their pairing.",
            "Native masked-residue reconstruction is an engineering proxy, not measured interaction utility.",
            "Passing cannot establish novelty or unseen-family biological benefit; failing blocks immediate escalation under this recipe.",
        ],
    }
    (out / "result.json").write_text(canonical_json(report) + "\n", encoding="utf-8")
    (out / "config.json").write_text(canonical_json(asdict(config)) + "\n", encoding="utf-8")
    print(json.dumps({
        "coverage": coverage,
        "actual_nll": actual_nll,
        "local_swap_nll": local_nll,
        "local_swap_minus_actual_nll": local_nll - actual_nll,
        "actual_registration_utility": actual_reg,
        "local_swap_registration_utility": local_reg,
        "local_swap_minus_actual_registration_utility": local_reg - actual_reg,
        "conditions": conditions,
        "escalate": escalation,
    }, indent=2, sort_keys=True))
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--seed", type=int, choices=(7,), default=7)
    parser.add_argument("--epochs", type=int, choices=(1,), default=1)
    args = parser.parse_args()
    run(args.manifest, args.output, SmokeConfig(seed=args.seed, epochs=args.epochs))


if __name__ == "__main__":
    main()
