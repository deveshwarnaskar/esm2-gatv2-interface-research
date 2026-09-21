"""PURPOSE: Adapter training with deterministic epoch-boundary checkpoints.
BIOLOGICAL MEANING: Learn masked native interface residues on train complexes;
select epoch using validation family NLL, never test performance.
INPUT: Immutable manifest, TrainConfig, frozen official ESM-2 checkpoint.
OUTPUT: Adapter/optimizer checkpoints, epoch history, validation-selected model.
SHAPES: Ragged list of B complexes; each logits [1,L+2,V], mask [L], scalar loss.
MATH: Batch loss=sum_b M_b*CE_b / sum_b M_b. Sequential backwards accumulate
gradients before one AdamW step. Frozen downstream layers transmit derivatives.
PREREQUISITES: autograd, zero_grad/backward/step, seeds, validation and checkpointing.
SOURCES: https://github.com/facebookresearch/esm/blob/main/esm/model/esm2.py
https://pytorch.org/tutorials/beginner/saving_loading_models.html
AdamW: https://arxiv.org/abs/1711.05101
"""
from dataclasses import dataclass, asdict
import hashlib
import math
import random
from pathlib import Path
import numpy as np
import torch
from ..adapter import CrossInterfaceAdapter
from ..model import InterfaceESM
from ..objectives import masked_loss
from ..data.dataset import ComplexDataset, make_loader, canonical_json
from ..evaluation.runner import evaluate


@dataclass(frozen=True)
class TrainConfig:
    backbone: str = "esm2_t6_8M_UR50D"
    attention: str = "gatv2"
    after_layer: int = 3
    hidden_dim: int = 64
    seed: int = 7
    epochs: int = 3
    batch_size: int = 2
    learning_rate: float = 0.001
    weight_decay: float = 0.01
    clip_norm: float = 1.0
    mask_fraction: float = 0.15
    mask_seed: int = 2026
    cutoff: float = 8.0
    device: str = "cpu"
    geometry: str = "ca"

    def validate(self):
        if self.geometry not in {"ca", "frames"}:
            raise ValueError("Unknown geometry")
        if self.attention not in {"mean", "gat", "gatv2"}:
            raise ValueError("Unknown attention")
        if min(self.epochs, self.batch_size, self.hidden_dim) < 1 or not 0 < self.mask_fraction <= 1:
            raise ValueError("Positive sizes and valid mask fraction required")
        if not all(math.isfinite(x) for x in (self.learning_rate, self.weight_decay, self.clip_norm, self.cutoff)):
            raise ValueError("Finite optimization/geometry settings required")
        if self.learning_rate <= 0 or self.weight_decay < 0 or self.clip_norm <= 0 or self.cutoff <= 0:
            raise ValueError("Invalid optimization/geometry settings")


def seed_everything(seed):
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)
    torch.use_deterministic_algorithms(True)


def backbone_digest(backbone):
    """Fingerprint actual frozen tensor bytes, not merely a checkpoint name."""
    sha = hashlib.sha256()
    for name, tensor in sorted(backbone.state_dict().items()):
        sha.update(name.encode())
        sha.update(tensor.detach().cpu().contiguous().numpy().tobytes())
    return sha.hexdigest()


def make_model(config, backbone=None):
    """Load official 8M/35M/150M only on explicit invocation."""
    config.validate()
    seed_everything(config.seed)
    if backbone is None:
        import esm
        allowed = {"esm2_t6_8M_UR50D", "esm2_t12_35M_UR50D", "esm2_t30_150M_UR50D"}
        if config.backbone not in allowed:
            raise ValueError("Unsupported checkpoint")
        backbone, _ = getattr(esm.pretrained, config.backbone)()
    # Match initialization across attention variants even if loading consumes RNG.
    seed_everything(config.seed)
    adapter = CrossInterfaceAdapter(backbone.embed_dim, hidden_dim=config.hidden_dim,
                                     attention=config.attention, edge_dim=33 if config.geometry == "frames" else 16)
    return InterfaceESM(backbone, adapter, config.after_layer).to(config.device)


def save_checkpoint(path, model, optimizer, config, manifest_sha, epoch, history,
                    best_nll, best_state, backbone_sha):
    """Atomic adapter-only save; original ESM weights stay in the upstream cache."""
    payload = dict(schema_version=1, adapter=model.adapter.state_dict(),
        optimizer=optimizer.state_dict(), config=asdict(config), manifest_sha=manifest_sha,
        backbone_sha=backbone_sha, epoch=epoch, history=history, best_nll=best_nll,
        best_state=best_state, torch_rng=torch.get_rng_state(),
        cuda_rng=torch.cuda.get_rng_state_all() if torch.cuda.is_available() else [],
        python_rng=random.getstate())
    path = Path(path)
    temp = path.with_suffix(path.suffix + ".part")
    torch.save(payload, temp)
    temp.replace(path)


def train(manifest, output_dir, config, *, resume=None, backbone=None):
    """Resume at epoch boundaries; reject altered data, model or training settings.

    Checkpoints contain tensors/basic containers and load with weights_only.
    The final partial minibatch uses its own denominator. This function never
    reads the test split. Validation masks are fixed while train masks vary by epoch.
    """
    config.validate()
    output = Path(output_dir)
    if output.exists() and any(output.iterdir()) and resume is None:
        raise FileExistsError("Nonempty run directory: resume explicitly or choose another")
    output.mkdir(parents=True, exist_ok=True)
    model = make_model(config, backbone)
    alphabet = model.backbone.alphabet
    frozen_sha = backbone_digest(model.backbone)
    kwargs = dict(mask_seed=config.mask_seed, mask_fraction=config.mask_fraction, cutoff=config.cutoff, geometry=config.geometry)
    train_data = ComplexDataset(manifest, "train", alphabet, **kwargs)
    val_data = ComplexDataset(manifest, "val", alphabet, **kwargs)
    optimizer = torch.optim.AdamW(model.adapter.parameters(), lr=config.learning_rate,
                                  weight_decay=config.weight_decay)
    start, history, best, best_state = 0, [], float("inf"), None
    if resume:
        ckpt = torch.load(resume, map_location=config.device, weights_only=True)
        old, new = dict(ckpt["config"]), asdict(config)
        old.setdefault("geometry", "ca")
        old.pop("epochs")
        new.pop("epochs")
        if old != new or ckpt["manifest_sha"] != train_data.manifest_sha or ckpt["backbone_sha"] != frozen_sha:
            raise ValueError("Resume configuration/data/backbone mismatch")
        model.adapter.load_state_dict(ckpt["adapter"])
        optimizer.load_state_dict(ckpt["optimizer"])
        start, history = ckpt["epoch"], ckpt["history"]
        best, best_state = ckpt["best_nll"], ckpt["best_state"]
        torch.set_rng_state(ckpt["torch_rng"].cpu())
        random.setstate(ckpt["python_rng"])
        if ckpt["cuda_rng"]:
            torch.cuda.set_rng_state_all([x.cpu() for x in ckpt["cuda_rng"]])
        if config.epochs <= start:
            raise ValueError("Resume needs at least one additional epoch")
    (output / "config.json").write_text(canonical_json(asdict(config)), encoding="utf-8")
    for epoch in range(start, config.epochs):
        model.train()
        train_data.epoch = epoch
        loader = make_loader(train_data, config.batch_size, shuffle=True, seed=config.seed+epoch)
        total_loss = total_masks = 0
        for batch in loader:
            denominator = sum(int(s.example.mask.sum()) for s in batch)
            optimizer.zero_grad(set_to_none=True)
            for sample in batch:
                x = sample.to(config.device).example
                loss = masked_loss(model(x.binder_tokens, x.target_tokens, x.graph), x.labels, x.mask)
                if not torch.isfinite(loss):
                    raise FloatingPointError("Nonfinite training loss")
                count = int(x.mask.sum())
                (loss * count / denominator).backward()
                total_loss += loss.item()*count
                total_masks += count
            torch.nn.utils.clip_grad_norm_(model.adapter.parameters(), config.clip_norm,
                                          error_if_nonfinite=True)
            optimizer.step()
        validation = evaluate(model, make_loader(val_data, config.batch_size), alphabet,
                              device=config.device)
        nll = validation["family_macro"]["nll"]
        history.append(dict(epoch=epoch+1, train_full_vocab_nll=total_loss/total_masks,
                            validation_canonical20_nll=nll, gate=model.adapter.gate.item()))
        if nll < best:
            best = nll
            best_state = {k: v.detach().cpu().clone() for k, v in model.adapter.state_dict().items()}
        save_checkpoint(output/"last.pt", model, optimizer, config, train_data.manifest_sha,
                        epoch+1, history, best, best_state, frozen_sha)
        (output/"history.json").write_text(canonical_json(history), encoding="utf-8")
        print(f"{config.attention} seed={config.seed} epoch={epoch+1} val_nll={nll:.6f}", flush=True)
    model.adapter.load_state_dict(best_state)
    torch.save(dict(adapter=best_state, config=asdict(config), manifest_sha=train_data.manifest_sha,
                    backbone_sha=frozen_sha, best_validation_nll=best), output/"best.pt")
    return model, history
