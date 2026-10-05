"""PURPOSE: Instrumented training for geometry diagnosis, never old-test tuning.
BIOLOGICAL MEANING: Distinguish failure to fit native residues from overfitting.
INPUT: Locked larger manifest and a small explicit GATv2 configuration.
OUTPUT: Per-epoch NLLs/gradients/update norms, graphs, adapter checkpoints and rows.
SHAPES: Ragged complexes; hidden [L,320], graphs [2,E], logits [1,L+2,33].
MATH: Training CE is mask-count weighted over batches. Fixed train-probe and
validation NLL renormalize the 20 canonical residues. Gradients are measured before
clipping, update norms after tanh gating. All diagnostics are detached scalars.
PREREQUISITES: Autograd, generalization, parameter versus activation gradients,
checkpoint state and distinct mask distributions in training/evaluation.
SOURCES: https://github.com/facebookresearch/esm ; https://arxiv.org/abs/2105.14491
https://pytorch.org/tutorials/beginner/saving_loading_models.html
"""

from dataclasses import dataclass, asdict, replace
from pathlib import Path
import math
import time
import torch
from ..model import InterfaceESM, load_small_esm2
from ..diagnostic_model import DiagnosticAdapter, graphs_for_pair
from ..factorized_model import FactorizedTargetAdapter
from ..pose_control_v3 import matched_wrong_pose_v3
from ..data.dataset import ComplexDataset, make_loader, canonical_json, digest
from ..evaluation.runner import evaluate
from ..evaluation.metrics import paired_difference
from ..objectives import masked_loss
from .trainer import seed_everything, backbone_digest, save_checkpoint


def cycle_intra_sources(graphs, example_id):
    """Nonphysical fold-identity control with matched edges and edge features.

    A bijective source-index cycle keeps every receiver degree, every source
    degree up to relabeling, and every original RBF value. It breaks the
    correspondence between source ESM states and actual nearby residues.
    Self-edges can result; this is an information ablation, never a pose decoy.
    """
    from ..diagnostic_model import GraphPair
    from ..graph import InterfaceGraph
    g = graphs.intra
    if g.n_target != g.n_binder or g.n_target < 2:
        raise ValueError("Intra cycle needs at least two binder residues")
    offset = 1 + int(digest(["intra-source-cycle-v1", example_id])[:12], 16) % (g.n_target - 1)
    edges = g.edge_index.clone()
    edges[0] = (edges[0] + offset) % g.n_target
    result = GraphPair(graphs.cross, InterfaceGraph(edges, g.edge_features,
                                                    g.n_target, g.n_binder))
    result.validate()
    return result


@dataclass(frozen=True)
class DiagnosisConfig:
    scope: str = "cross"
    geometry: str = "ca"
    connectivity: str = "8"
    after_layer: int = 3
    learning_rate: float = 0.001
    seed: int = 7
    epochs: int = 2
    batch_size: int = 4
    hidden_dim: int = 64
    weight_decay: float = 0.01
    clip_norm: float = 1.0
    mask_seed: int = 49317
    mask_fraction: float = 0.15
    device: str = "cpu"
    factorized_mode: str | None = None
    wrong_pose_v3: bool = False
    factorized_attention: str = "gatv2"
    intra_graph_control: str | None = None

    def validate(self):
        if self.intra_graph_control not in {None, "source_cycle"}:
            raise ValueError("Invalid intrachain control")
        if self.intra_graph_control and (
            self.factorized_mode != "intra" or self.geometry != "ca" or
            self.connectivity != "8" or self.wrong_pose_v3
        ):
            raise ValueError("Intrachain control requires native CA 8 A eligibility")
        if self.factorized_attention not in {"gatv2", "mean"}:
            raise ValueError("Invalid factorized attention")
        if self.wrong_pose_v3 and (self.factorized_mode != "pose" or
                                   self.connectivity != "8" or self.geometry != "ca"):
            raise ValueError("V3 control requires pose-only, CA, 8 A graph")
        if self.factorized_mode is not None and self.factorized_mode not in FactorizedTargetAdapter.MODES:
            raise ValueError("Invalid factorized mode")
        if self.scope not in {"cross", "intra", "both"} or self.geometry not in {
            "ca",
            "frames",
        }:
            raise ValueError("Invalid subarchitecture")
        if (
            self.connectivity not in {"8", "10", "12", "knn8"}
            or not 1 <= self.after_layer < 6
        ):
            raise ValueError("Invalid graph/layer")
        if (
            min(self.epochs, self.batch_size, self.hidden_dim) < 1
            or not 0 < self.mask_fraction <= 1
        ):
            raise ValueError("Invalid sizes")
        if not all(
            math.isfinite(x)
            for x in (self.learning_rate, self.weight_decay, self.clip_norm)
        ):
            raise ValueError("Nonfinite optimizer settings")
        if self.learning_rate <= 0 or self.weight_decay < 0 or self.clip_norm <= 0:
            raise ValueError("Invalid optimizer")


class DiagnosticDataset(ComplexDataset):
    """Masks always use native 8 A eligibility, irrespective of message connectivity."""

    def __init__(self, manifest, split, alphabet, config):
        super().__init__(
            manifest,
            split,
            alphabet,
            mask_seed=config.mask_seed,
            mask_fraction=config.mask_fraction,
            cutoff=8.0,
            geometry="ca",
        )
        self.pose_audits = []
        if config.wrong_pose_v3:
            controls = [matched_wrong_pose_v3(p, config.connectivity,
                                              config.geometry, attempts=256)
                        for p in self.pairs]
            self.graphs = [x.graph for x in controls]
            self.pose_audits = [x.audit for x in controls]
        else:
            self.graphs = [
                graphs_for_pair(p, config.connectivity, config.geometry) for p in self.pairs
            ]
        if config.intra_graph_control == "source_cycle":
            self.graphs = [cycle_intra_sources(g, r["example_id"])
                           for g, r in zip(self.graphs, self.records)]

    def __getitem__(self, index):
        sample = super().__getitem__(index)
        family = self.records[index]["provenance"].get(
            "diagnostic_component", sample.family
        )
        return replace(
            sample,
            family=family,
            example=replace(sample.example, graph=self.graphs[index]),
        )


def make_model(config):
    config.validate()
    seed_everything(config.seed)
    backbone, _ = load_small_esm2()
    seed_everything(config.seed)
    adapter = (
        DiagnosticAdapter(backbone.embed_dim, config.scope, config.geometry,
                          config.hidden_dim)
        if config.factorized_mode is None else
        FactorizedTargetAdapter(backbone.embed_dim, config.geometry,
                                config.hidden_dim, config.factorized_mode,
                                attention=config.factorized_attention)
    )
    return InterfaceESM(backbone, adapter, config.after_layer).to(config.device)


def graph_summary(data):
    rows = []
    for i in range(len(data)):
        sample = data[i]
        x = sample.example
        row = dict(id=sample.example_id, masked=int(x.mask.sum()))
        for name in ("cross", "intra"):
            g = getattr(x.graph, name)
            degree = torch.bincount(g.edge_index[1], minlength=g.n_binder)[x.mask]
            row[name] = dict(
                edges=g.edge_index.shape[1],
                masked_degrees=degree.tolist(),
                average_degree=float(degree.float().mean()),
                single_neighbors=int((degree == 1).sum()),
            )
        rows.append(row)
    return rows


def fit(manifest, output, config, *, resume=None):
    """Train and score train-probe/validation only. No test split forward exists here."""
    config.validate()
    torch.set_num_threads(1)
    output = Path(output)
    if output.exists() and any(output.iterdir()) and resume is None:
        raise FileExistsError("Run already exists")
    output.mkdir(parents=True, exist_ok=True)
    started = time.perf_counter()
    model = make_model(config)
    alphabet = model.backbone.alphabet
    sha = backbone_digest(model.backbone)
    train_data = DiagnosticDataset(manifest, "train", alphabet, config)
    val = DiagnosticDataset(manifest, "val", alphabet, config)
    # Materialize fixed epoch-zero samples; training masks subsequently change.
    probe_indices = sorted(
        range(len(train_data)),
        key=lambda i: digest(["train-probe", train_data.records[i]["example_id"]]),
    )[:64]
    probe = [train_data[i] for i in probe_indices]
    base_train = evaluate(
        model.backbone, make_loader(probe), alphabet, plain=True, device=config.device
    )
    base_val = evaluate(
        model.backbone, make_loader(val), alphabet, plain=True, device=config.device
    )
    optimizer = torch.optim.AdamW(
        model.adapter.parameters(),
        lr=config.learning_rate,
        weight_decay=config.weight_decay,
    )
    start = 0
    history = []
    best = float("inf")
    best_state = None
    if resume:
        c = torch.load(resume, map_location=config.device, weights_only=True)
        if (
            c["config"] != asdict(config)
            or c["manifest_sha"] != train_data.manifest_sha
            or c["backbone_sha"] != sha
        ):
            raise ValueError("Resume configuration/data/backbone mismatch")
        model.adapter.load_state_dict(c["adapter"])
        optimizer.load_state_dict(c["optimizer"])
        start = c["epoch"]
        history = c["history"]
        best = c["best_nll"]
        best_state = c["best_state"]
        torch.set_rng_state(c["torch_rng"].cpu())
        import random

        random.setstate(c["python_rng"])
        if c["cuda_rng"]:
            torch.cuda.set_rng_state_all(c["cuda_rng"])
    (output / "config.json").write_text(canonical_json(asdict(config)))
    graphs = dict(train=graph_summary(train_data), val=graph_summary(val))
    (output / "graphs.json").write_text(canonical_json(graphs))
    if config.wrong_pose_v3:
        (output / "pose_audit.json").write_text(canonical_json(dict(
            train=train_data.pose_audits, val=val.pose_audits)))
    for epoch in range(start, config.epochs):
        model.train()
        train_data.epoch = epoch
        total = 0.0
        masks = 0
        steps = []
        for batch in make_loader(
            train_data, config.batch_size, shuffle=True, seed=config.seed + epoch
        ):
            optimizer.zero_grad(set_to_none=True)
            denom = sum(int(s.example.mask.sum()) for s in batch)
            updates = {name: [] for name in model.adapter.branches}
            for sample in batch:
                x = sample.to(config.device).example
                loss = masked_loss(
                    model(x.binder_tokens, x.target_tokens, x.graph), x.labels, x.mask
                )
                if not torch.isfinite(loss):
                    raise FloatingPointError("Nonfinite loss")
                count = int(x.mask.sum())
                (loss * count / denom).backward()
                total += loss.item() * count
                masks += count
                for name, value in model.adapter.last_updates.items():
                    updates[name].append(value)
            gate_grads = {
                name: float(b.gate.grad) for name, b in model.adapter.branches.items()
            }
            norm = torch.nn.utils.clip_grad_norm_(
                model.adapter.parameters(), config.clip_norm, error_if_nonfinite=True
            )
            step = dict(
                adapter_grad_norm_preclip=float(norm), masked=denom, branches={}
            )
            for name, branch in model.adapter.branches.items():
                step["branches"][name] = dict(
                    gate_before_step=float(branch.gate.detach()),
                    gate_gradient_preclip=gate_grads[name],
                    gated_update_norm=sum(updates[name]) / len(updates[name]),
                )
            steps.append(step)
            optimizer.step()
        validation = evaluate(model, make_loader(val), alphabet, device=config.device)
        train_probe = evaluate(
            model, make_loader(probe), alphabet, device=config.device
        )
        nll = validation["family_macro"]["nll"]
        record = dict(
            epoch=epoch + 1,
            train_full_vocab_nll=total / masks,
            training_mask_count=masks,
            train_probe_canonical20_nll=train_probe["family_macro"]["nll"],
            validation_canonical20_nll=nll,
            train_probe_delta=paired_difference(
                train_probe["rows"], base_train["rows"]
            ),
            validation_delta=paired_difference(validation["rows"], base_val["rows"]),
            steps=steps,
            gates={
                name: float(b.gate.detach())
                for name, b in model.adapter.branches.items()
            },
        )
        history.append(record)
        if nll < best:
            best = nll
            best_state = {
                k: v.detach().cpu().clone()
                for k, v in model.adapter.state_dict().items()
            }
        save_checkpoint(
            output / "last.pt",
            model,
            optimizer,
            config,
            train_data.manifest_sha,
            epoch + 1,
            history,
            best,
            best_state,
            sha,
        )
        (output / "history.json").write_text(canonical_json(history))
        print(
            output.name,
            "epoch",
            epoch + 1,
            "train",
            round(record["train_probe_canonical20_nll"], 5),
            "val",
            round(nll, 5),
            flush=True,
        )
    model.adapter.load_state_dict(best_state)
    torch.save(
        dict(
            adapter=best_state,
            config=asdict(config),
            manifest_sha=train_data.manifest_sha,
            backbone_sha=sha,
            best_validation_nll=best,
        ),
        output / "best.pt",
    )
    validation = evaluate(model, make_loader(val), alphabet, device=config.device)
    train_probe = evaluate(model, make_loader(probe), alphabet, device=config.device)
    report = dict(
        config=asdict(config),
        manifest_sha=train_data.manifest_sha,
        backbone_sha=sha,
        validation=validation,
        train_probe=train_probe,
        base_validation=base_val,
        base_train_probe=base_train,
        paired_validation=paired_difference(validation["rows"], base_val["rows"]),
        paired_train_probe=paired_difference(train_probe["rows"], base_train["rows"]),
        parameters=sum(p.numel() for p in model.adapter.parameters()),
        history=history,
        wall_seconds=time.perf_counter() - started,
        test_evaluated=False,
    )
    (output / "result.json").write_text(canonical_json(report))
    return report
