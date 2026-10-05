"""Run one frozen arm/seed of the bounded successor mechanism pilot.

The script consumes only the frozen ProteinMPNN-P0/geometry cache. It trains on
20 frozen train complexes for exactly 100 epochs and evaluates the 7 frozen
development records exactly once, after the final optimizer step. It performs
no checkpoint selection and never reads the original PR #5 validation/final holdout.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import torch

from interface_esm.counterfactual_residual import GeometricInterfaceResidual
from interface_esm.graph import InterfaceGraph
from interface_esm.successor_pilot import (
    build_design_graph,
    deterministic_target_null,
    mechanism_pilot_loss,
    target_one_hot,
)

CONFIG_SHA256 = "2f9920be375675a1f00d5ac48928b19dc6dd1d58050c2b3a0e65e7e0799dae77"
SPLIT_SHA256 = "af04715f1407416627a9bb4f6a19816aeb99ff4df1f642d953d430fed97019a8"
CACHE_SHA256 = "d08c3581d77b43112a81336027aeb6acc17f868e2342394a88f54a798525ff17"
ARMS = {"no_cf": 0.0, "counterfactual": 1.0}
SEEDS = (7, 17, 27)
TRAINING_STATUS_PATH = Path("configs/successor_v0_training_status_20261005.json")


def assert_training_authorized(path: Path = TRAINING_STATUS_PATH) -> dict:
    status = json.loads(path.read_text(encoding="utf-8"))
    if status.get("training_allowed") is not True:
        raise RuntimeError(
            "V0 successor training is paused by the exact-mechanism collision audit; "
            "a new explicit training-authorization commit is required before any development score"
        )
    return status


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def canonical_json(value) -> str:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def record_inputs(row: dict):
    base = torch.tensor(row["base_log_probs"], dtype=torch.float32)
    native_tokens = torch.tensor(row["native_tokens"], dtype=torch.long)
    target_ca = torch.tensor(row["target_ca"], dtype=torch.float32)
    wrong_target_ca = torch.tensor(row["wrong_target_ca"], dtype=torch.float32)
    binder_ca = torch.tensor(row["binder_design_ca"], dtype=torch.float32)
    design = torch.arange(binder_ca.shape[0], dtype=torch.long)
    target = target_one_hot(row["target_sequence"])
    null_target = target_one_hot(deterministic_target_null(row["target_sequence"], row["example_id"]))
    native_graph = build_design_graph(target_ca, binder_ca, design, cutoff=8.0, n_rbf=16)
    wrong_graph = build_design_graph(wrong_target_ca, binder_ca, design, cutoff=8.0, n_rbf=16)
    if base.shape != target.new_empty((base.shape[0], 20)).shape:
        raise ValueError("cached base logits must be [N_design,20]")
    if native_tokens.shape != base.shape[:1]:
        raise ValueError("cached native token count differs from design count")
    return base, native_tokens, target, null_target, native_graph, wrong_graph


def forward_conditions(model: GeometricInterfaceResidual, row: dict):
    base, tokens, target, null_target, native_graph, wrong_graph = record_inputs(row)
    binder_hidden = base
    native = model(binder_hidden, target, base, native_graph)
    wrong = model(binder_hidden, target, base, wrong_graph)
    null = model(binder_hidden, null_target, base, native_graph)
    return base, tokens, native, wrong, null


def empty_graph_like(n_target: int, n_binder: int, edge_dim: int = 16) -> InterfaceGraph:
    return InterfaceGraph(
        edge_index=torch.empty((2, 0), dtype=torch.long),
        edge_features=torch.empty((0, edge_dim), dtype=torch.float32),
        n_target=n_target,
        n_binder=n_binder,
    )


def evaluate_record(model: GeometricInterfaceResidual, row: dict, beta: float) -> dict:
    base, tokens, native, wrong, null = forward_conditions(model, row)
    loss = mechanism_pilot_loss(
        base, native.conditioned_logits, wrong.conditioned_logits,
        null.conditioned_logits, tokens, beta_counterfactual=beta,
        native_weight=1.0, pose_margin=0.2,
        target_identity_weight=0.5, target_identity_margin=0.1,
    )
    target = target_one_hot(row["target_sequence"])
    empty = empty_graph_like(len(row["target_sequence"]), base.shape[0])
    no_edge = model(base, target, base, empty)
    exact_zero = bool(torch.equal(no_edge.residual_logits, torch.zeros_like(base)) and
                      torch.equal(no_edge.conditioned_logits, base))
    return {
        "example_id": row["example_id"],
        "pdb_id": row["pdb_id"],
        "family_id": row["family_id"],
        "n_design": int(tokens.numel()),
        "delta_pose": float((loss.native_utility - loss.wrong_utility).mean().detach()),
        "native_utility": float(loss.native_utility.mean().detach()),
        "wrong_utility": float(loss.wrong_utility.mean().detach()),
        "null_utility": float(loss.null_utility.mean().detach()),
        "target_identity_drop": float((loss.native_utility - loss.null_utility).mean().detach()),
        "native_ce": float(loss.native_ce.detach()),
        "counterfactual_loss": float(loss.counterfactual.detach()),
        "target_identity_loss": float(loss.target_identity.detach()),
        "no_cross_edge_exact_zero": exact_zero,
    }


def run(cache_path: Path, config_path: Path, output_dir: Path, arm: str, seed: int) -> dict:
    assert_training_authorized()
    if arm not in ARMS or seed not in SEEDS:
        raise ValueError("unregistered arm or seed")
    if output_dir.exists():
        raise FileExistsError("pilot output directory already exists; development must not be re-read")
    if sha256_file(cache_path) != CACHE_SHA256:
        raise ValueError("frozen successor cache SHA256 changed")
    if sha256_file(config_path) != CONFIG_SHA256:
        raise ValueError("frozen successor training config SHA256 changed")
    cache = json.loads(cache_path.read_text(encoding="utf-8"))
    cfg = json.loads(config_path.read_text(encoding="utf-8"))
    if cache["config_sha256"] != CONFIG_SHA256 or cache["split_manifest_sha256"] != SPLIT_SHA256:
        raise ValueError("cache provenance differs from frozen config/split")
    train = [r for r in cache["records"] if r["split"] == "train"]
    dev = [r for r in cache["records"] if r["split"] == "development"]
    if len(train) != 20 or len(dev) != 7:
        raise ValueError("frozen pilot requires exactly 20 train and 7 development records")

    torch.set_num_threads(1)
    torch.use_deterministic_algorithms(True)
    torch.manual_seed(seed)
    model = GeometricInterfaceResidual(20, 20, 16, hidden_dim=64, detach_base=True)
    optimizer = torch.optim.AdamW(model.parameters(), lr=1e-3, weight_decay=1e-4)
    beta = ARMS[arm]
    final_train = None
    for epoch in range(100):
        generator = torch.Generator().manual_seed(seed * 1000 + epoch)
        order = torch.randperm(len(train), generator=generator).tolist()
        sums = {"total": 0.0, "native_ce": 0.0, "cf": 0.0, "target_id": 0.0}
        model.train()
        for index in order:
            base, tokens, native, wrong, null = forward_conditions(model, train[index])
            loss = mechanism_pilot_loss(
                base, native.conditioned_logits, wrong.conditioned_logits,
                null.conditioned_logits, tokens, beta_counterfactual=beta,
                native_weight=1.0, pose_margin=0.2,
                target_identity_weight=0.5, target_identity_margin=0.1,
            )
            optimizer.zero_grad(set_to_none=True)
            loss.total.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            optimizer.step()
            sums["total"] += float(loss.total.detach())
            sums["native_ce"] += float(loss.native_ce.detach())
            sums["cf"] += float(loss.counterfactual.detach())
            sums["target_id"] += float(loss.target_identity.detach())
        final_train = {k: v / len(train) for k, v in sums.items()}

    # First and only development evaluation for this arm/seed happens here.
    model.eval()
    with torch.no_grad():
        development = [evaluate_record(model, row, beta) for row in dev]

    output_dir.mkdir(parents=True, exist_ok=False)
    checkpoint = output_dir / "final.pt"
    torch.save(model.state_dict(), checkpoint)
    payload = {
        "schema_version": 1,
        "status": "FROZEN_SUCCESSOR_ARM_COMPLETE",
        "arm": arm,
        "seed": seed,
        "beta_counterfactual": beta,
        "epochs": 100,
        "train_records": 20,
        "development_records": 7,
        "config_sha256": CONFIG_SHA256,
        "split_manifest_sha256": SPLIT_SHA256,
        "cache_sha256": CACHE_SHA256,
        "checkpoint_sha256": sha256_file(checkpoint),
        "final_epoch_train_metrics": final_train,
        "development": development,
        "scope": {
            "development_evaluations": 1,
            "checkpoint_selected_on_development": False,
            "original_pr5_validation_used": False,
            "original_final_holdout_used": False,
            "independent_confirmation": False,
        },
    }
    result_path = output_dir / "result.json"
    result_path.write_text(canonical_json(payload) + "\n", encoding="utf-8")
    print(canonical_json({
        "arm": arm, "seed": seed, "result_sha256": sha256_file(result_path),
        "checkpoint_sha256": payload["checkpoint_sha256"],
    }), flush=True)
    return payload


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cache", type=Path, required=True)
    ap.add_argument("--config", type=Path, required=True)
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--arm", choices=tuple(ARMS), required=True)
    ap.add_argument("--seed", type=int, choices=SEEDS, required=True)
    args = ap.parse_args()
    run(args.cache, args.config, args.output_dir, args.arm, args.seed)


if __name__ == "__main__":
    main()
