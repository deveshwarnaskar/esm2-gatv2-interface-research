#!/usr/bin/env python3
from __future__ import annotations

import argparse
import importlib.util
import json
import math
import sys
from pathlib import Path

import numpy as np
import torch
from torch import nn

AA20 = "ACDEFGHIKLMNPQRSTVWY"
MUTANT_FEATURES = 20
BOOTSTRAPS = 10_000
BOOTSTRAP_SEED = 20261008


def load_v8_module():
    path = Path(__file__).with_name("run_v8_relational_target_switch_diagnostic.py")
    spec = importlib.util.spec_from_file_location("v8_frozen_runner", path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load frozen V8 runner from {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


V8 = load_v8_module()


class V19SRModel(nn.Module):
    """Parameter-matched normalized 20-AA partner residual.

    The input context has the frozen V8 layout:
    [protein | site | window | WT(20) | MUT(20) | position].
    MUT is used only to select an output amino-acid coordinate and is removed
    before the learned encoder, so the distribution is not conditioned on the
    requested mutant identity.
    """

    def __init__(self, context_dim: int, partner_dim: int):
        super().__init__()
        if context_dim <= MUTANT_FEATURES:
            raise ValueError("context is too small for frozen V8 mutation layout")
        hidden = 32
        compact_context_dim = context_dim - MUTANT_FEATURES
        self.context = nn.Linear(compact_context_dim, hidden, bias=False)
        self.partner = nn.Linear(partner_dim, hidden, bias=False)
        self.bias = nn.Parameter(torch.zeros(hidden))
        self.out = nn.Linear(hidden, len(AA20))

    @staticmethod
    def indices(context: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        wt = context[:, -41:-21].argmax(dim=-1)
        mut = context[:, -21:-1].argmax(dim=-1)
        return wt, mut

    @staticmethod
    def compact_context(context: torch.Tensor) -> torch.Tensor:
        # Keep protein/site/window/WT and position; delete the mutant one-hot.
        return torch.cat([context[:, :-21], context[:, -1:]], dim=-1)

    def residual_logits(self, context: torch.Tensor, partner: torch.Tensor) -> torch.Tensor:
        compact = self.compact_context(context)
        hidden = torch.relu(self.context(compact) + self.partner(partner) + self.bias)
        return self.out(hidden)

    @staticmethod
    def mutation_log_odds(
        residual_logits: torch.Tensor,
        wt_index: torch.Tensor,
        mut_index: torch.Tensor,
    ) -> torch.Tensor:
        logp = torch.log_softmax(residual_logits, dim=-1)
        mut = logp.gather(1, mut_index[:, None]).squeeze(1)
        wt = logp.gather(1, wt_index[:, None]).squeeze(1)
        return mut - wt

    @classmethod
    def pair_score_from_logits(
        cls,
        logits1: torch.Tensor,
        logits0: torch.Tensor,
        wt_index: torch.Tensor,
        mut_index: torch.Tensor,
    ) -> torch.Tensor:
        return cls.mutation_log_odds(logits1, wt_index, mut_index) - cls.mutation_log_odds(
            logits0, wt_index, mut_index
        )

    def forward(self, context, partner1, partner0):
        wt, mut = self.indices(context)
        logits1 = self.residual_logits(context, partner1)
        logits0 = self.residual_logits(context, partner0)
        return self.pair_score_from_logits(logits1, logits0, wt, mut)


def sanity_checks(context_dim: int, partner_dim: int) -> dict:
    torch.manual_seed(1919)
    model = V19SRModel(context_dim, partner_dim)
    batch = 11
    context = torch.randn(batch, context_dim)
    # Replace the frozen WT/MUT slots with valid one-hots.
    context[:, -41:-1] = 0.0
    wt = torch.arange(batch) % 20
    mut = (wt + 7) % 20
    context[torch.arange(batch), context_dim - 41 + wt] = 1.0
    context[torch.arange(batch), context_dim - 21 + mut] = 1.0
    partner1 = torch.randn(batch, partner_dim)
    partner0 = torch.randn(batch, partner_dim)

    with torch.no_grad():
        l1 = model.residual_logits(context, partner1)
        l0 = model.residual_logits(context, partner0)
        p1 = torch.softmax(l1, dim=-1)
        score = model.pair_score_from_logits(l1, l0, wt, mut)
        scalar_shift = torch.randn(batch, 1)
        scalar_score = model.pair_score_from_logits(l1 + scalar_shift, l0 - scalar_shift, wt, mut)
        aa_shift = torch.randn(1, 20)
        vector_score = model.pair_score_from_logits(l1 + aa_shift, l0 + aa_shift, wt, mut)
        swapped = model.pair_score_from_logits(l0, l1, wt, mut)

    baseline = V8.IndependentPartnerModel(context_dim, partner_dim)
    sr_params = V8.count_parameters(model)
    b_params = V8.count_parameters(baseline)
    relative_param_gap = abs(sr_params - b_params) / b_params
    checks = {
        "normalization_max_abs_error": float(torch.max(torch.abs(p1.sum(dim=-1) - 1.0))),
        "partner_scalar_shift_score_max_abs_error": float(torch.max(torch.abs(score - scalar_score))),
        "shared_aa_vector_shift_score_max_abs_error": float(torch.max(torch.abs(score - vector_score))),
        "partner_swap_antisymmetry_max_abs_error": float(torch.max(torch.abs(score + swapped))),
        "v19_sr_parameter_count": sr_params,
        "v8_b_parameter_count": b_params,
        "relative_parameter_gap": relative_param_gap,
    }
    passed = (
        checks["normalization_max_abs_error"] < 1e-6
        and checks["partner_scalar_shift_score_max_abs_error"] < 1e-6
        and checks["shared_aa_vector_shift_score_max_abs_error"] < 1e-6
        and checks["partner_swap_antisymmetry_max_abs_error"] < 1e-6
        and relative_param_gap <= 0.02
    )
    return {"passed": passed, "checks": checks}


def seed_mean_macro(results: dict, arm: str) -> float:
    return float(np.mean([run["development"]["macro_log_loss"] for run in results[arm]["seed_runs"]]))


def paired_bootstrap(rows: list[dict], baseline_runs: list[dict], sr_runs: list[dict]) -> dict:
    components = sorted({row["component_id"] for row in rows})
    per_component = {}
    for component in components:
        b = np.mean([run["development"]["component_losses"][component] for run in baseline_runs])
        d = np.mean([run["development"]["component_losses"][component] for run in sr_runs])
        per_component[component] = float(d - b)
    observed = float(np.mean(list(per_component.values())))
    values = np.array([per_component[c] for c in components], dtype=float)
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    reps = np.empty(BOOTSTRAPS, dtype=float)
    for i in range(BOOTSTRAPS):
        reps[i] = rng.choice(values, size=len(values), replace=True).mean()
    lo, hi = np.quantile(reps, [0.025, 0.975])
    return {
        "observed_D_minus_B_macro_log_loss": observed,
        "ci95": [float(lo), float(hi)],
        "bootstrap_repeats": BOOTSTRAPS,
        "bootstrap_seed": BOOTSTRAP_SEED,
        "per_component_seed_averaged_difference": per_component,
    }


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
        raise RuntimeError(f"V19-SR pre-fit sanity failed: {sanity}")

    arms = {
        "B_independent_partner_reproduction": V8.IndependentPartnerModel,
        "D_v19_sr_normalized_20aa": V19SRModel,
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
            dev_prob = V8.predict(model, data["development"])
            metrics = V8.component_metrics(data["development"].rows, dev_prob)
            seed_runs.append(
                {
                    "seed": seed,
                    "training": training,
                    "development": metrics,
                    "development_probabilities": dev_prob.tolist(),
                }
            )
        results[arm_name] = {"seed_runs": seed_runs}

    b_runs = results["B_independent_partner_reproduction"]["seed_runs"]
    d_runs = results["D_v19_sr_normalized_20aa"]["seed_runs"]
    comparison = paired_bootstrap(data["development"].rows, b_runs, d_runs)
    b_macro = seed_mean_macro(results, "B_independent_partner_reproduction")
    d_macro = seed_mean_macro(results, "D_v19_sr_normalized_20aa")

    historical = json.loads(v8_eval_path.read_text())
    historical_b_macro = float(
        np.mean(
            [
                run["development"]["macro_log_loss"]
                for run in historical["development"]["B_independent_partner"]["seed_runs"]
            ]
        )
    )
    baseline_reproduction_error = abs(b_macro - historical_b_macro)

    development_pass = comparison["observed_D_minus_B_macro_log_loss"] < 0 and comparison["ci95"][1] < 0
    output = {
        "schema_version": 1,
        "status": "V19_SR_DEV_PASS_CONFIRMATION_STILL_SEALED" if development_pass else "V19_SR_DEV_FAIL_CONFIRMATION_NOT_EVALUATED",
        "novelty_claim": "NONE",
        "biological_validation": false,
        "confirmation_evaluated": false,
        "sanity": sanity,
        "config": {
            "seeds": list(V8.SEEDS),
            "max_epochs": V8.MAX_EPOCHS,
            "patience": V8.PATIENCE,
            "learning_rate": V8.LEARNING_RATE,
            "weight_decay": V8.WEIGHT_DECAY,
            "primary_metric": "equal-connected-component macro binary log loss",
            "candidate": "normalized 20-AA partner residual; mutant identity selects output coordinate but is excluded from encoder",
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
            "baseline_reproduction_abs_error": baseline_reproduction_error,
            "V19_SR_seed_mean_macro_log_loss": d_macro,
            "D_minus_B_seed_mean_macro_log_loss": d_macro - b_macro,
        },
        "development_D_minus_B": comparison,
        "development_pass": development_pass,
        "decision": (
            "V19-SR passes this development capability gate; freeze a separate confirmation protocol before any sealed confirmation scoring"
            if development_pass
            else "reject V19-SR under the frozen sequence-only development capability gate; do not score sealed confirmation"
        ),
    }

    if baseline_reproduction_error > 1e-7:
        output["status"] = "V19_SR_GATE_INVALID_BASELINE_REPRODUCTION_MISMATCH"
        output["development_pass"] = false
        output["decision"] = "invalidate gate because the frozen V8-B baseline did not reproduce closely enough"

    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(output, indent=2, sort_keys=True) + "\n")
    print(
        json.dumps(
            {
                "status": output["status"],
                "summary": output["summary"],
                "comparison": comparison,
                "decision": output["decision"],
            },
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
