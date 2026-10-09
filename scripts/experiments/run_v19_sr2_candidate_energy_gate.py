#!/usr/bin/env python3
from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import torch
from torch import nn

AA20 = "ACDEFGHIKLMNPQRSTVWY"


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


HERE = Path(__file__).resolve().parent
V19 = load_module("v19_sr_frozen_runner", HERE / "run_v19_sr_development_gate.py")
V8 = V19.V8


class V19SR2Model(nn.Module):
    """Exact-parameter-match candidate-conditioned 20-AA energy model."""

    def __init__(self, context_dim: int, partner_dim: int):
        super().__init__()
        hidden = 32
        compact_context_dim = context_dim - 20
        self.context = nn.Linear(compact_context_dim, hidden, bias=False)
        self.partner = nn.Linear(partner_dim, hidden, bias=False)
        self.aa_embedding = nn.Parameter(torch.zeros(len(AA20), hidden))
        self.bias = nn.Parameter(torch.zeros(hidden))
        self.energy = nn.Linear(hidden, 1)
        nn.init.normal_(self.aa_embedding, mean=0.0, std=0.02)

    @staticmethod
    def indices(context: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        wt = context[:, -41:-21].argmax(dim=-1)
        mut = context[:, -21:-1].argmax(dim=-1)
        return wt, mut

    @staticmethod
    def compact_context(context: torch.Tensor) -> torch.Tensor:
        return torch.cat([context[:, :-21], context[:, -1:]], dim=-1)

    def residual_logits(self, context: torch.Tensor, partner: torch.Tensor) -> torch.Tensor:
        base = self.context(self.compact_context(context)) + self.partner(partner) + self.bias
        hidden = torch.relu(base[:, None, :] + self.aa_embedding[None, :, :])
        return self.energy(hidden).squeeze(-1)

    @staticmethod
    def mutation_log_odds(logits: torch.Tensor, wt: torch.Tensor, mut: torch.Tensor) -> torch.Tensor:
        logp = torch.log_softmax(logits, dim=-1)
        return logp.gather(1, mut[:, None]).squeeze(1) - logp.gather(1, wt[:, None]).squeeze(1)

    @classmethod
    def pair_score_from_logits(
        cls,
        logits1: torch.Tensor,
        logits0: torch.Tensor,
        wt: torch.Tensor,
        mut: torch.Tensor,
    ) -> torch.Tensor:
        return cls.mutation_log_odds(logits1, wt, mut) - cls.mutation_log_odds(logits0, wt, mut)

    def forward(self, context, partner1, partner0):
        wt, mut = self.indices(context)
        return self.pair_score_from_logits(
            self.residual_logits(context, partner1),
            self.residual_logits(context, partner0),
            wt,
            mut,
        )


def sanity_checks(context_dim: int, partner_dim: int) -> dict:
    torch.manual_seed(1920)
    model = V19SR2Model(context_dim, partner_dim)
    baseline = V8.IndependentPartnerModel(context_dim, partner_dim)
    batch = 13
    context = torch.randn(batch, context_dim)
    context[:, -41:-1] = 0.0
    wt = torch.arange(batch) % 20
    mut = (wt + 9) % 20
    context[torch.arange(batch), context_dim - 41 + wt] = 1.0
    context[torch.arange(batch), context_dim - 21 + mut] = 1.0
    partner1 = torch.randn(batch, partner_dim)
    partner0 = torch.randn(batch, partner_dim)

    with torch.no_grad():
        l1 = model.residual_logits(context, partner1)
        l0 = model.residual_logits(context, partner0)
        p1 = torch.softmax(l1, dim=-1)
        score = model.pair_score_from_logits(l1, l0, wt, mut)
        scalar1 = torch.randn(batch, 1)
        scalar0 = torch.randn(batch, 1)
        scalar_score = model.pair_score_from_logits(l1 + scalar1, l0 + scalar0, wt, mut)
        aa_shift = torch.randn(1, 20)
        aa_score = model.pair_score_from_logits(l1 + aa_shift, l0 + aa_shift, wt, mut)
        swapped = model.pair_score_from_logits(l0, l1, wt, mut)

    sr2_params = V8.count_parameters(model)
    b_params = V8.count_parameters(baseline)
    checks = {
        "normalization_max_abs_error": float(torch.max(torch.abs(p1.sum(dim=-1) - 1.0))),
        "partner_scalar_shift_score_max_abs_error": float(torch.max(torch.abs(score - scalar_score))),
        "shared_aa_vector_shift_score_max_abs_error": float(torch.max(torch.abs(score - aa_score))),
        "partner_swap_antisymmetry_max_abs_error": float(torch.max(torch.abs(score + swapped))),
        "sr2_parameter_count": sr2_params,
        "v8_b_parameter_count": b_params,
        "parameter_count_difference": sr2_params - b_params,
    }
    passed = (
        checks["normalization_max_abs_error"] < 1e-6
        and checks["partner_scalar_shift_score_max_abs_error"] < 1e-6
        and checks["shared_aa_vector_shift_score_max_abs_error"] < 1e-6
        and checks["partner_swap_antisymmetry_max_abs_error"] < 1e-6
        and sr2_params == b_params
    )
    return {"passed": passed, "checks": checks}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--split", required=True)
    parser.add_argument("--embeddings", required=True)
    parser.add_argument("--embedding-metadata", required=True)
    parser.add_argument("--v8-evaluation", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    split_path = Path(args.split)
    embeddings_path = Path(args.embeddings)
    metadata_path = Path(args.embedding_metadata)
    v8_eval_path = Path(args.v8_evaluation)
    split = json.loads(split_path.read_text())
    data, context_dim, partner_dim = V8.build_features(split, embeddings_path)

    sanity = sanity_checks(context_dim, partner_dim)
    if not sanity["passed"]:
        raise RuntimeError(f"SR2 pre-fit sanity failed: {sanity}")

    arms = {
        "B_independent_partner_reproduction": V8.IndependentPartnerModel,
        "E_v19_sr2_candidate_conditioned_energy": V19SR2Model,
    }
    results = {}
    for arm_name, model_class in arms.items():
        seed_runs = []
        for seed in V8.SEEDS:
            model, training = V8.train_one(
                model_class,
                context_dim,
                partner_dim,
                data["train"],
                data["development"],
                seed,
            )
            probabilities = V8.predict(model, data["development"])
            metrics = V8.component_metrics(data["development"].rows, probabilities)
            seed_runs.append(
                {
                    "seed": seed,
                    "training": training,
                    "development": metrics,
                    "development_probabilities": probabilities.tolist(),
                }
            )
        results[arm_name] = {"seed_runs": seed_runs}

    b_runs = results["B_independent_partner_reproduction"]["seed_runs"]
    e_runs = results["E_v19_sr2_candidate_conditioned_energy"]["seed_runs"]
    comparison = V19.paired_bootstrap(data["development"].rows, b_runs, e_runs)
    b_macro = V19.seed_mean_macro(results, "B_independent_partner_reproduction")
    e_macro = V19.seed_mean_macro(results, "E_v19_sr2_candidate_conditioned_energy")

    historical = json.loads(v8_eval_path.read_text())
    historical_b_macro = float(
        np.mean(
            [
                run["development"]["macro_log_loss"]
                for run in historical["development"]["B_independent_partner"]["seed_runs"]
            ]
        )
    )
    reproduction_error = abs(b_macro - historical_b_macro)
    observed = comparison["observed_D_minus_B_macro_log_loss"]
    development_pass = observed < 0 and comparison["ci95"][1] < 0

    status = "V19_SR2_DEV_PASS_CONFIRMATION_STILL_SEALED" if development_pass else "V19_SR2_DEV_FAIL_CONFIRMATION_NOT_EVALUATED"
    decision = (
        "SR2 passes development; freeze a separate confirmation protocol before any sealed confirmation scoring"
        if development_pass
        else "reject SR2 and stop this sequence-only architecture search; do not score sealed confirmation"
    )
    if reproduction_error > 1e-7:
        status = "V19_SR2_GATE_INVALID_BASELINE_REPRODUCTION_MISMATCH"
        development_pass = False
        decision = "invalidate SR2 gate because the frozen V8-B baseline did not reproduce closely enough"

    output = {
        "schema_version": 1,
        "status": status,
        "novelty_claim": "NONE",
        "biological_validation": False,
        "confirmation_evaluated": False,
        "sanity": sanity,
        "config": {
            "seeds": list(V8.SEEDS),
            "max_epochs": V8.MAX_EPOCHS,
            "patience": V8.PATIENCE,
            "learning_rate": V8.LEARNING_RATE,
            "weight_decay": V8.WEIGHT_DECAY,
            "primary_metric": "equal-connected-component macro binary log loss",
            "candidate": "candidate-AA embedding enters before the nonlinearity; shared scalar energy evaluated across all 20 amino acids",
        },
        "hashes": {
            "split_manifest_sha256": V8.sha256(split_path),
            "embeddings_sha256": V8.sha256(embeddings_path),
            "embedding_metadata_sha256": V8.sha256(metadata_path),
            "historical_v8_evaluation_sha256": V8.sha256(v8_eval_path),
        },
        "development": results,
        "summary": {
            "V8_B_reproduced_seed_mean_macro_log_loss": b_macro,
            "V8_B_historical_seed_mean_macro_log_loss": historical_b_macro,
            "baseline_reproduction_abs_error": reproduction_error,
            "V19_SR2_seed_mean_macro_log_loss": e_macro,
            "SR2_minus_B_seed_mean_macro_log_loss": e_macro - b_macro,
        },
        "development_SR2_minus_B": comparison,
        "development_pass": development_pass,
        "decision": decision,
    }
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(output, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"status": status, "summary": output["summary"], "comparison": comparison, "decision": decision}, sort_keys=True))


if __name__ == "__main__":
    main()
