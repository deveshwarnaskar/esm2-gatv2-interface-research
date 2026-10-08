"""Separately frozen V14 paired actual-vs-registration-null training smoke."""
from __future__ import annotations

import argparse
import copy
from dataclasses import asdict
from pathlib import Path

import torch
from torch.nn import functional as F

from .data.dataset import ComplexDataset, make_loader, canonical_json
from .evaluation.metrics import paired_difference
from .evaluation.runner import evaluate
from .model import load_small_esm2
from .objectives import masked_loss
from .training.trainer import backbone_digest, seed_everything
from .v14_smoke import (
    SmokeConfig, EXPECTED_PARENT, _validate_manifest, _make_arm,
    registration_roll, trainable_parameters,
)


def _fit_paired(model, train_data, config: SmokeConfig):
    model.train()
    train_data.epoch = 0
    loader = make_loader(train_data, config.batch_size, shuffle=True, seed=config.seed)
    optimizer = torch.optim.AdamW(model.adapter.parameters(), lr=config.learning_rate,
                                  weight_decay=config.weight_decay)
    total_actual = 0.0
    total_rolled = 0.0
    total_objective = 0.0
    total_masks = 0
    for batch in loader:
        denominator = sum(int(s.example.mask.sum()) for s in batch)
        optimizer.zero_grad(set_to_none=True)
        for sample in batch:
            moved = sample.to(config.device)
            actual = moved.example
            rolled = registration_roll(moved)
            logits_actual = model(actual.binder_tokens, actual.target_tokens, actual.graph)
            logits_rolled = model(rolled.binder_tokens, rolled.target_tokens, rolled.graph)
            ce_actual = masked_loss(logits_actual, actual.labels, actual.mask)
            ce_rolled = masked_loss(logits_rolled, rolled.labels, rolled.mask)
            objective = ce_actual + F.softplus(ce_actual - ce_rolled)
            if not torch.isfinite(objective):
                raise FloatingPointError("Nonfinite paired V14 objective")
            count = int(actual.mask.sum())
            term = objective * count / denominator
            if term.requires_grad:
                term.backward()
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
    }


def run(manifest: str | Path, output: str | Path,
        config: SmokeConfig = SmokeConfig()):
    doc = _validate_manifest(manifest)
    if config.epochs != 1:
        raise ValueError("Frozen paired follow-up is exactly one epoch")
    out = Path(output)
    if out.exists() and any(out.iterdir()):
        raise FileExistsError("Output directory must be new/empty")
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
    for arm in ("standard", "v14"):
        model = _make_arm(copy.deepcopy(base_backbone), arm, config)
        train_data = ComplexDataset(manifest, "train", alphabet,
                                    mask_seed=config.mask_seed,
                                    mask_fraction=config.mask_fraction,
                                    cutoff=config.cutoff, geometry="ca")
        training = _fit_paired(model, train_data, config)
        actual = evaluate(model, make_loader(val_data, config.batch_size), alphabet,
                          device=config.device)
        rolled = evaluate(model, make_loader(val_data, config.batch_size), alphabet,
                          device=config.device, transform=registration_roll)
        vs_base = paired_difference(actual["rows"], base_eval["rows"], seed=20261008)
        actual_vs_rolled = paired_difference(actual["rows"], rolled["rows"], seed=20261008)
        arms[arm] = {
            "trainable_parameters": trainable_parameters(model.adapter),
            "training": training,
            "final_gate": float(model.adapter.gate.detach().cpu()),
            "actual": actual,
            "rolled_registration": rolled,
            "paired_vs_frozen_esm": vs_base,
            "actual_vs_rolled_registration": actual_vs_rolled,
            "registration_utility": -actual_vs_rolled["delta_nll"],
        }

    gap = arms["v14"]["trainable_parameters"] - arms["standard"]["trainable_parameters"]
    if abs(gap) > 100:
        raise AssertionError("Parameter gap exceeded frozen matched-budget limit")
    nll_gap = (arms["v14"]["actual"]["family_macro"]["nll"] -
               arms["standard"]["actual"]["family_macro"]["nll"])
    utility_gain = arms["v14"]["registration_utility"] - arms["standard"]["registration_utility"]
    escalate = nll_gap <= 0.02 and utility_gain >= 0.005
    report = {
        "schema_version": 1,
        "status": "V14_PAIRED_REGISTRATION_TRAINING_FOLLOWUP",
        "novelty_claim": "NONE",
        "original_reconstruction_only_v14_result_remains_negative": True,
        "independent_validation": False,
        "original_validation_or_final_holdout_scored": False,
        "manifest_sha256": doc["sha256"],
        "parent_manifest_sha256": EXPECTED_PARENT,
        "config": asdict(config),
        "paired_objective": "CE_actual + softplus(CE_actual - CE_roll)",
        "backbone_sha256": backbone_sha,
        "base_validation": base_eval,
        "arms": arms,
        "parameter_gap_v14_minus_standard": gap,
        "decision_metrics": {
            "v14_minus_standard_actual_family_nll": nll_gap,
            "v14_minus_standard_registration_utility": utility_gain,
            "nll_threshold": 0.02,
            "registration_utility_threshold": 0.005,
        },
        "escalate": escalate,
        "decision": "ESCALATE" if escalate else "TERMINATE_V14_AS_LEADING_CANDIDATE",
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
        "nll_gap": r["decision_metrics"]["v14_minus_standard_actual_family_nll"],
        "registration_utility_gain": r["decision_metrics"]["v14_minus_standard_registration_utility"],
        "standard_registration_utility": r["arms"]["standard"]["registration_utility"],
        "v14_registration_utility": r["arms"]["v14"]["registration_utility"],
    }))


if __name__ == "__main__":
    main()
