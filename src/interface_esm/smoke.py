"""Run a single transparent optimization step on artificial software-test data.

Run `python -m interface_esm.smoke --pretrained` for the official 8M backbone.
Without the flag, use random tiny ESM weights to test wiring offline. Neither
option trains a useful protein model: the coordinates are fabricated, and no
held-out biological dataset is used. Read PROJECT_SPEC.md before real training.
"""
import argparse
import json
import torch
from esm.model.esm2 import ESM2
from . import CrossInterfaceAdapter, InterfaceESM, build_interface_graph, load_small_esm2
from .objectives import mask_residues, masked_loss


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pretrained", action="store_true")
    args = parser.parse_args()
    torch.manual_seed(7)
    torch.set_num_threads(1)
    if args.pretrained:
        backbone, alphabet = load_small_esm2()
        layer = 3
    else:
        backbone = ESM2(num_layers=3, embed_dim=32, attention_heads=4)
        alphabet, layer = backbone.alphabet, 1
    converter = alphabet.get_batch_converter()
    labels = converter([("artificial_binder", "ACDE")])[2]
    target = converter([("artificial_target", "KLM")])[2]
    mask = torch.tensor([False, True, False, False])
    binder = mask_residues(labels, mask, alphabet.mask_idx)
    target_ca = torch.tensor([[0., 0., 0.], [3., 0., 0.], [7., 1., 0.]])
    binder_ca = torch.tensor([[0., 4., 0.], [3., 4., 0.], [7., 4., 0.], [20., 0., 0.]])
    graph = build_interface_graph(target_ca, binder_ca)
    model = InterfaceESM(backbone, CrossInterfaceAdapter(backbone.embed_dim), layer)
    model.train()
    optimizer = torch.optim.AdamW(model.adapter.parameters(), lr=1e-3)
    with torch.no_grad():
        base = backbone(binder)["logits"]
        initial = model(binder, target, graph)
    loss = masked_loss(model(binder, target, graph), labels, mask)
    loss.backward()
    gate_gradient = model.adapter.gate.grad.item()
    optimizer.step()
    with torch.no_grad():
        after = model(binder, target, graph)
    print(json.dumps({
        "purpose": "artificial software smoke test; not a biological result",
        "pretrained": args.pretrained,
        "torch_version": torch.__version__,
        "trainable_parameters": sum(p.numel() for p in model.parameters() if p.requires_grad),
        "total_parameters": sum(p.numel() for p in model.parameters()),
        "initial_max_logit_difference": (initial - base).abs().max().item(),
        "masked_loss_before_step": loss.item(),
        "gate_gradient": gate_gradient,
        "gate_after_step": model.adapter.gate.item(),
        "max_logit_change_after_step": (after - initial).abs().max().item(),
        "backbone_has_gradients": any(p.grad is not None for p in backbone.parameters()),
    }, indent=2))


if __name__ == "__main__":
    main()
