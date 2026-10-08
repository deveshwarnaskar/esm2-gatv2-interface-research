#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
import json
import math
import random
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import torch
from torch import nn

SEEDS = (7, 17, 27)
MAX_EPOCHS = 500
PATIENCE = 60
LEARNING_RATE = 1e-3
WEIGHT_DECAY = 1e-3
BOOTSTRAPS = 10_000
BOOTSTRAP_SEED = 20261008
AA20 = "ACDEFGHIKLMNPQRSTVWY"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def l2(vector: np.ndarray) -> np.ndarray:
    norm = float(np.linalg.norm(vector))
    return vector / max(norm, 1e-12)


def one_hot(aa: str) -> np.ndarray:
    output = np.zeros(len(AA20), dtype=np.float32)
    output[AA20.index(aa)] = 1.0
    return output


def binary_log_loss(labels: np.ndarray, probabilities: np.ndarray) -> float:
    p = np.clip(probabilities, 1e-7, 1 - 1e-7)
    return float(-np.mean(labels * np.log(p) + (1 - labels) * np.log(1 - p)))


def balanced_accuracy(labels: np.ndarray, probabilities: np.ndarray) -> float:
    pred = probabilities >= 0.5
    values = []
    for label in (0, 1):
        mask = labels == label
        if mask.any():
            values.append(float(np.mean(pred[mask] == label)))
    return float(np.mean(values)) if values else float("nan")


def auroc(labels: np.ndarray, probabilities: np.ndarray) -> float | None:
    labels = labels.astype(int)
    n_pos = int((labels == 1).sum())
    n_neg = int((labels == 0).sum())
    if n_pos == 0 or n_neg == 0:
        return None
    order = np.argsort(probabilities, kind="mergesort")
    ranks = np.empty(len(probabilities), dtype=float)
    sorted_probs = probabilities[order]
    i = 0
    while i < len(order):
        j = i + 1
        while j < len(order) and sorted_probs[j] == sorted_probs[i]:
            j += 1
        mean_rank = (i + 1 + j) / 2.0
        ranks[order[i:j]] = mean_rank
        i = j
    rank_sum = float(ranks[labels == 1].sum())
    return (rank_sum - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg)


def component_metrics(rows: list[dict], probabilities: np.ndarray) -> dict:
    labels = np.array([r["label_first_is_increase"] for r in rows], dtype=float)
    by_component: dict[str, list[int]] = {}
    for index, row in enumerate(rows):
        by_component.setdefault(row["component_id"], []).append(index)
    component_losses = {}
    component_accuracy = {}
    for component, indices in sorted(by_component.items()):
        y = labels[indices]
        p = probabilities[indices]
        component_losses[component] = binary_log_loss(y, p)
        component_accuracy[component] = float(np.mean((p >= 0.5) == y))
    return {
        "macro_log_loss": float(np.mean(list(component_losses.values()))),
        "balanced_accuracy": balanced_accuracy(labels, probabilities),
        "auroc": auroc(labels, probabilities),
        "row_accuracy": float(np.mean((probabilities >= 0.5) == labels)),
        "component_losses": component_losses,
        "component_accuracy": component_accuracy,
    }


@dataclass
class Dataset:
    rows: list[dict]
    context: torch.Tensor
    partner1: torch.Tensor
    partner0: torch.Tensor
    labels: torch.Tensor


class BlindModel(nn.Module):
    def __init__(self, context_dim: int):
        super().__init__()
        self.network = nn.Sequential(
            nn.Linear(context_dim, 32),
            nn.ReLU(),
            nn.Linear(32, 1),
        )

    def forward(self, context, partner1, partner0):
        return self.network(context).squeeze(-1)


class IndependentPartnerModel(nn.Module):
    def __init__(self, context_dim: int, partner_dim: int):
        super().__init__()
        hidden = 32
        self.context = nn.Linear(context_dim, hidden, bias=False)
        self.partner = nn.Linear(partner_dim, hidden, bias=False)
        self.bias = nn.Parameter(torch.zeros(hidden))
        self.out = nn.Linear(hidden, 1)

    def score(self, context, partner):
        hidden = torch.relu(self.context(context) + self.partner(partner) + self.bias)
        return self.out(hidden).squeeze(-1)

    def forward(self, context, partner1, partner0):
        return self.score(context, partner1) - self.score(context, partner0)


class JointTargetSwitchModel(nn.Module):
    def __init__(self, context_dim: int, partner_dim: int):
        super().__init__()
        # hidden=26 keeps parameter count close to the independent hidden=32 arm.
        hidden = 26
        self.context = nn.Linear(context_dim, hidden, bias=False)
        self.partner_first = nn.Linear(partner_dim, hidden, bias=False)
        self.partner_second = nn.Linear(partner_dim, hidden, bias=False)
        self.bias = nn.Parameter(torch.zeros(hidden))
        self.out = nn.Linear(hidden, 1)

    def ordered(self, context, first, second):
        hidden = torch.relu(
            self.context(context)
            + self.partner_first(first)
            + self.partner_second(second)
            + self.bias
        )
        return self.out(hidden).squeeze(-1)

    def forward(self, context, partner1, partner0):
        # Exact partner-swap antisymmetry by construction.
        return self.ordered(context, partner1, partner0) - self.ordered(context, partner0, partner1)


def count_parameters(model: nn.Module) -> int:
    return sum(parameter.numel() for parameter in model.parameters() if parameter.requires_grad)


def build_features(split: dict, embeddings_path: Path) -> tuple[dict[str, Dataset], int, int]:
    archive = np.load(embeddings_path, allow_pickle=True)
    accessions = [str(x) for x in archive["accessions"]]
    globals_by_accession = {
        accession: l2(vector.astype(np.float32))
        for accession, vector in zip(accessions, archive["global_embeddings"])
    }
    case_keys = [str(x) for x in archive["case_keys"]]
    site_by_case = {
        key: l2(vector.astype(np.float32))
        for key, vector in zip(case_keys, archive["local_site_embeddings"])
    }
    window_by_case = {
        key: l2(vector.astype(np.float32))
        for key, vector in zip(case_keys, archive["local_window_embeddings"])
    }

    result = {}
    for partition in ("train", "development", "confirmation"):
        rows = [row for row in split["rows"] if row["partition"] == partition]
        context = []
        partner1 = []
        partner0 = []
        labels = []
        for row in rows:
            protein = globals_by_accession[row["protein"]]
            site = site_by_case[row["case_key"]]
            window = window_by_case[row["case_key"]]
            length = max(int(row["position"]), 1)
            # The full protein length is not stored in the manifest; normalized position is
            # recovered from the sequence embedding metadata only indirectly, so we use log1p
            # absolute position as a bounded deterministic covariate instead of guessing length.
            position_feature = np.array([math.log1p(length) / math.log1p(5000.0)], dtype=np.float32)
            context.append(
                np.concatenate(
                    [protein, site, window, one_hot(row["wt"]), one_hot(row["mut"]), position_feature]
                )
            )
            partner1.append(globals_by_accession[row["partner_1"]])
            partner0.append(globals_by_accession[row["partner_0"]])
            labels.append(float(row["label_first_is_increase"]))
        result[partition] = Dataset(
            rows=rows,
            context=torch.tensor(np.stack(context), dtype=torch.float32),
            partner1=torch.tensor(np.stack(partner1), dtype=torch.float32),
            partner0=torch.tensor(np.stack(partner0), dtype=torch.float32),
            labels=torch.tensor(labels, dtype=torch.float32),
        )
    context_dim = result["train"].context.shape[1]
    partner_dim = result["train"].partner1.shape[1]
    return result, int(context_dim), int(partner_dim)


def train_one(model_class, context_dim: int, partner_dim: int, train: Dataset, dev: Dataset, seed: int):
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    if model_class is BlindModel:
        model = model_class(context_dim)
    else:
        model = model_class(context_dim, partner_dim)
    optimizer = torch.optim.AdamW(model.parameters(), lr=LEARNING_RATE, weight_decay=WEIGHT_DECAY)
    criterion = nn.BCEWithLogitsLoss()
    best_loss = float("inf")
    best_state = None
    best_epoch = None
    remaining = PATIENCE
    history = []
    for epoch in range(1, MAX_EPOCHS + 1):
        model.train()
        optimizer.zero_grad(set_to_none=True)
        logits = model(train.context, train.partner1, train.partner0)
        loss = criterion(logits, train.labels)
        loss.backward()
        optimizer.step()
        model.eval()
        with torch.no_grad():
            dev_logits = model(dev.context, dev.partner1, dev.partner0)
            dev_prob = torch.sigmoid(dev_logits).cpu().numpy()
            dev_metrics = component_metrics(dev.rows, dev_prob)
        history.append({"epoch": epoch, "train_loss": float(loss.item()), "dev_macro_log_loss": dev_metrics["macro_log_loss"]})
        if dev_metrics["macro_log_loss"] < best_loss - 1e-8:
            best_loss = dev_metrics["macro_log_loss"]
            best_epoch = epoch
            best_state = {key: value.detach().cpu().clone() for key, value in model.state_dict().items()}
            remaining = PATIENCE
        else:
            remaining -= 1
        if remaining <= 0:
            break
    assert best_state is not None
    model.load_state_dict(best_state)
    model.eval()
    return model, {"best_epoch": best_epoch, "history": history, "parameter_count": count_parameters(model)}


def predict(model: nn.Module, dataset: Dataset) -> np.ndarray:
    model.eval()
    with torch.no_grad():
        return torch.sigmoid(model(dataset.context, dataset.partner1, dataset.partner0)).cpu().numpy()


def paired_bootstrap_ci(rows: list[dict], b_seed_losses: list[dict], c_seed_losses: list[dict]):
    components = sorted({row["component_id"] for row in rows})
    per_component = {}
    for component in components:
        b = np.mean([seed_losses[component] for seed_losses in b_seed_losses])
        c = np.mean([seed_losses[component] for seed_losses in c_seed_losses])
        per_component[component] = float(c - b)
    observed = float(np.mean(list(per_component.values())))
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    values = np.array([per_component[c] for c in components], dtype=float)
    reps = np.empty(BOOTSTRAPS, dtype=float)
    for i in range(BOOTSTRAPS):
        sample = rng.choice(values, size=len(values), replace=True)
        reps[i] = sample.mean()
    lo, hi = np.quantile(reps, [0.025, 0.975])
    return {
        "observed_C_minus_B_macro_log_loss": observed,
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
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    split_path = Path(args.split)
    embeddings_path = Path(args.embeddings)
    metadata_path = Path(args.embedding_metadata)
    split = json.loads(split_path.read_text())
    data, context_dim, partner_dim = build_features(split, embeddings_path)

    arms = {
        "A_partner_blind": BlindModel,
        "B_independent_partner": IndependentPartnerModel,
        "C_joint_target_switch": JointTargetSwitchModel,
    }
    results = {}
    trained = {}
    for arm_name, model_class in arms.items():
        seed_runs = []
        trained[arm_name] = []
        for seed in SEEDS:
            model, training = train_one(
                model_class,
                context_dim,
                partner_dim,
                data["train"],
                data["development"],
                seed,
            )
            dev_prob = predict(model, data["development"])
            metrics = component_metrics(data["development"].rows, dev_prob)
            seed_runs.append({"seed": seed, "training": training, "development": metrics, "development_probabilities": dev_prob.tolist()})
            trained[arm_name].append(model)
        results[arm_name] = {"seed_runs": seed_runs}

    b_losses = [run["development"]["component_losses"] for run in results["B_independent_partner"]["seed_runs"]]
    c_losses = [run["development"]["component_losses"] for run in results["C_joint_target_switch"]["seed_runs"]]
    comparison = paired_bootstrap_ci(data["development"].rows, b_losses, c_losses)
    development_pass = (
        comparison["observed_C_minus_B_macro_log_loss"] < 0
        and comparison["ci95"][1] < 0
    )

    confirmation = None
    if development_pass:
        confirmation = {}
        for arm_name in arms:
            seed_metrics = []
            for model in trained[arm_name]:
                probabilities = predict(model, data["confirmation"])
                seed_metrics.append(component_metrics(data["confirmation"].rows, probabilities))
            confirmation[arm_name] = seed_metrics
        b_confirm = [metrics["component_losses"] for metrics in confirmation["B_independent_partner"]]
        c_confirm = [metrics["component_losses"] for metrics in confirmation["C_joint_target_switch"]]
        confirm_comparison = paired_bootstrap_ci(data["confirmation"].rows, b_confirm, c_confirm)
        confirmation["C_minus_B"] = confirm_comparison
        confirmation["same_sign_improvement"] = confirm_comparison["observed_C_minus_B_macro_log_loss"] < 0

    output = {
        "schema_version": 1,
        "status": (
            "V8_RELATIONAL_DEV_PASS_CONFIRMATION_EVALUATED"
            if development_pass
            else "V8_RELATIONAL_DEV_FAIL_CONFIRMATION_NOT_EVALUATED"
        ),
        "novelty_claim": "NONE",
        "architecture_claim": "NONE",
        "config": {
            "seeds": list(SEEDS),
            "max_epochs": MAX_EPOCHS,
            "patience": PATIENCE,
            "learning_rate": LEARNING_RATE,
            "weight_decay": WEIGHT_DECAY,
            "context_dim": context_dim,
            "partner_dim": partner_dim,
            "primary_metric": "equal-connected-component macro binary log loss",
        },
        "hashes": {
            "split_manifest_sha256": sha256(split_path),
            "embeddings_sha256": sha256(embeddings_path),
            "embedding_metadata_sha256": sha256(metadata_path),
        },
        "partition_stats": split["partition_stats"],
        "development": results,
        "development_C_minus_B": comparison,
        "development_pass": development_pass,
        "confirmation": confirmation,
        "decision": (
            "relational mechanism advances only to exact architecture audit; confirmation still does not prove novelty"
            if development_pass and confirmation and confirmation["same_sign_improvement"]
            else "reject the V8 relational target-switch mechanism under the frozen diagnostic"
        ),
    }
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(output, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "status": output["status"],
        "development_C_minus_B": comparison,
        "development_pass": development_pass,
        "confirmation_same_sign": None if confirmation is None else confirmation["same_sign_improvement"],
        "decision": output["decision"],
    }, sort_keys=True))


if __name__ == "__main__":
    main()
