"""PURPOSE: Execute official ProteinMPNN baselines without vendoring upstream code.

The historical repository baseline is CA-ProteinMPNN v_48_020.  A second runner
uses the official full-backbone N/CA/C/O v_48_020 weights for the stronger
matched-pose comparison.  Both expose identical conditional scoring semantics:
all queried binder native tokens are replaced by X, visible residues decode
first, the queried position next, and every other queried position last.

SOURCES: Dauparas et al. https://doi.org/10.1126/science.add2187
https://github.com/dauparas/ProteinMPNN/blob/8907e6671bfbfc92303b5f79c4b5e6ce47cdef57/protein_mpnn_utils.py
"""
from dataclasses import dataclass
import hashlib
import importlib.util
from pathlib import Path
import torch
from .baselines import AA_ORDER


@dataclass(frozen=True)
class ProteinMPNNBackboneChain:
    """Aligned chain carrying both the repository N/CA/C view and N/CA/C/O.

    ``backbone``/``atom_mask`` intentionally mirror ``AlignedChain`` so the
    generic intervention validator can enforce sequence and rigid-pose identity.
    The full ProteinMPNN runner additionally consumes ``backbone4``.
    """

    sequence: str
    residue_ids: tuple[tuple[int, str], ...]
    backbone: torch.Tensor
    atom_mask: torch.Tensor
    backbone4: torch.Tensor
    atom4_mask: torch.Tensor
    sequence_scope: str = "observed_polymer"

    def validate(self):
        n = len(self.sequence)
        if not n or any(a not in AA_ORDER for a in self.sequence):
            raise ValueError("Nonempty canonical sequence required")
        if len(self.residue_ids) != n or len(set(self.residue_ids)) != n:
            raise ValueError("Residue IDs must be unique and sequence-aligned")
        if self.backbone.shape != (n, 3, 3) or not self.backbone.is_floating_point():
            raise ValueError("Backbone must be floating [L,3,3]")
        if self.atom_mask.shape != (n, 3) or self.atom_mask.dtype != torch.bool:
            raise ValueError("Atom mask must be boolean [L,3]")
        if self.backbone4.shape != (n, 4, 3) or not self.backbone4.is_floating_point():
            raise ValueError("Full backbone must be floating [L,4,3]")
        if self.atom4_mask.shape != (n, 4) or self.atom4_mask.dtype != torch.bool:
            raise ValueError("Full atom mask must be boolean [L,4]")
        devices = {self.backbone.device, self.atom_mask.device,
                   self.backbone4.device, self.atom4_mask.device}
        if len(devices) != 1:
            raise ValueError("Backbone tensors and masks must share a device")
        if not (torch.isfinite(self.backbone).all() and torch.isfinite(self.backbone4).all()):
            raise ValueError("Finite backbone coordinates required")
        if not torch.equal(self.backbone, self.backbone4[:, :3]):
            raise ValueError("N/CA/C views must agree exactly")
        if not torch.equal(self.atom_mask, self.atom4_mask[:, :3]):
            raise ValueError("N/CA/C masks must agree exactly")


def _load_official(source, checkpoint, device, *, ca_only):
    source, checkpoint = Path(source), Path(checkpoint)
    spec = importlib.util.spec_from_file_location("official_proteinmpnn", source)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    weights = torch.load(checkpoint, map_location="cpu", weights_only=True)
    model = module.ProteinMPNN(
        num_letters=21, node_features=128, edge_features=128,
        hidden_dim=128, num_encoder_layers=3, num_decoder_layers=3,
        k_neighbors=weights["num_edges"], augment_eps=0., ca_only=ca_only,
    ).to(device)
    model.load_state_dict(weights["model_state_dict"])
    model.requires_grad_(False).eval()
    return source, checkpoint, model


class ProteinMPNNConditional:
    """Official CA-ProteinMPNN v_48_020 conditional native-token scorer."""

    def __init__(self, source, checkpoint, device="cpu"):
        source, checkpoint, self.model = _load_official(
            source, checkpoint, device, ca_only=True)
        self.device = device
        self.provenance = dict(
            source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
            checkpoint_sha256=hashlib.sha256(checkpoint.read_bytes()).hexdigest(),
            model="CA-ProteinMPNN v_48_020",
            decoding="visible-first, query-next, remaining-masked-last",
            geometry="both partners CA coordinates, including intra-chain geometry",
        )

    def tensors(self, pair, binder_mask, *, include_target=True):
        """Build CA-only official inputs, replacing every hidden token by X=20."""
        nt, nb = len(pair.target.sequence), len(pair.binder.sequence)
        if binder_mask.dtype != torch.bool or binder_mask.shape != (nb,) or not binder_mask.any():
            raise ValueError("Nonempty boolean binder mask required")
        if include_target:
            x = torch.cat((pair.target.backbone[:, 1], pair.binder.backbone[:, 1]))[None].to(self.device)
            valid = torch.cat((pair.target.atom_mask[:, 1], pair.binder.atom_mask[:, 1]))[None].to(self.device).float()
            seq_text = pair.target.sequence + pair.binder.sequence
            hidden = torch.cat((torch.zeros(nt, dtype=torch.bool), binder_mask.cpu())).to(self.device)
            residue_idx = torch.arange(nt + nb, device=self.device)[None]
            residue_idx[:, nt:] += 200
            chain = torch.ones((1, nt + nb), dtype=torch.long, device=self.device)
            chain[:, nt:] = 2
        else:
            x = pair.binder.backbone[:, 1][None].to(self.device)
            valid = pair.binder.atom_mask[:, 1][None].to(self.device).float()
            seq_text = pair.binder.sequence
            hidden = binder_mask.to(self.device)
            residue_idx = torch.arange(nb, device=self.device)[None]
            chain = torch.ones((1, nb), dtype=torch.long, device=self.device)
        seq = torch.tensor([[AA_ORDER.index(a) for a in seq_text]], device=self.device)
        seq[0, hidden] = 20
        if not valid[0, hidden].all():
            raise ValueError("All queried positions require CA coordinates")
        return x, seq, valid, hidden, residue_idx, chain

    @torch.no_grad()
    def __call__(self, pair, binder_mask, *, include_target=True):
        x, seq, valid, hidden, indices, chain = self.tensors(
            pair, binder_mask, include_target=include_target)
        positions = hidden.nonzero().flatten()
        visible = (~hidden).nonzero().flatten()
        rows = []
        for position in positions:
            order = torch.cat((visible, position[None], positions[positions != position]))[None]
            log_probs = self.model(
                x, seq, valid, hidden[None].float(), indices, chain,
                torch.zeros_like(valid), use_input_decoding_order=True,
                decoding_order=order,
            )
            rows.append(log_probs[0, position, :20].log_softmax(-1))
        return torch.stack(rows)


class ProteinMPNNBackboneConditional(ProteinMPNNConditional):
    """Official full-backbone N/CA/C/O ProteinMPNN v_48_020 scorer."""

    def __init__(self, source, checkpoint, device="cpu"):
        source, checkpoint, self.model = _load_official(
            source, checkpoint, device, ca_only=False)
        self.device = device
        self.provenance = dict(
            source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
            checkpoint_sha256=hashlib.sha256(checkpoint.read_bytes()).hexdigest(),
            model="ProteinMPNN v_48_020 full backbone",
            decoding="visible-first, query-next, remaining-masked-last",
            geometry="both partners N/CA/C/O backbone coordinates",
        )

    @staticmethod
    def _full(chain):
        chain.validate()
        if not hasattr(chain, "backbone4") or not hasattr(chain, "atom4_mask"):
            raise TypeError("Full-backbone ProteinMPNN requires N/CA/C/O chain tensors")
        return chain.backbone4, chain.atom4_mask

    def tensors(self, pair, binder_mask, *, include_target=True):
        nt, nb = len(pair.target.sequence), len(pair.binder.sequence)
        if binder_mask.dtype != torch.bool or binder_mask.shape != (nb,) or not binder_mask.any():
            raise ValueError("Nonempty boolean binder mask required")
        binder_x, binder_atoms = self._full(pair.binder)
        binder_valid = binder_atoms.all(-1)
        if include_target:
            target_x, target_atoms = self._full(pair.target)
            target_valid = target_atoms.all(-1)
            x = torch.cat((target_x, binder_x))[None].to(self.device)
            valid = torch.cat((target_valid, binder_valid))[None].to(self.device).float()
            seq_text = pair.target.sequence + pair.binder.sequence
            hidden = torch.cat((torch.zeros(nt, dtype=torch.bool), binder_mask.cpu())).to(self.device)
            residue_idx = torch.arange(nt + nb, device=self.device)[None]
            residue_idx[:, nt:] += 200
            chain = torch.ones((1, nt + nb), dtype=torch.long, device=self.device)
            chain[:, nt:] = 2
        else:
            x = binder_x[None].to(self.device)
            valid = binder_valid[None].to(self.device).float()
            seq_text = pair.binder.sequence
            hidden = binder_mask.to(self.device)
            residue_idx = torch.arange(nb, device=self.device)[None]
            chain = torch.ones((1, nb), dtype=torch.long, device=self.device)
        seq = torch.tensor([[AA_ORDER.index(a) for a in seq_text]], device=self.device)
        seq[0, hidden] = 20
        if not valid[0, hidden].all():
            raise ValueError("All queried positions require complete N/CA/C/O backbone")
        return x, seq, valid, hidden, residue_idx, chain


def main():
    """Evaluate official CA weights on the repository manifest/mask protocol."""
    import argparse
    import time
    import psutil
    from .data.dataset import ComplexDataset, canonical_json
    from .evaluation.metrics import score_log_probs, aggregate
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True)
    parser.add_argument("--checkpoint", required=True)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    if Path(args.output).exists():
        raise FileExistsError("External result already exists")
    torch.set_num_threads(1)
    from esm.data import Alphabet
    data = ComplexDataset(args.manifest, "test", Alphabet.from_architecture("ESM-1b"))
    runner = ProteinMPNNConditional(args.source, args.checkpoint)
    start = time.perf_counter()
    rows = []
    peak = psutil.Process().memory_info().rss
    for i, pair in enumerate(data.pairs):
        sample = data[i]
        probs = runner(pair, sample.example.mask)
        native = torch.tensor([AA_ORDER.index(a) for a in pair.binder.sequence])[sample.example.mask]
        rows.append(dict(example_id=sample.example_id, family=sample.family,
            positions=sample.example.mask.nonzero().flatten().tolist(), **score_log_probs(probs, native)))
        peak = max(peak, psutil.Process().memory_info().rss)
    report = dict(manifest_sha256=data.manifest_sha, provenance=runner.provenance,
        rows=rows, **aggregate(rows), runtime_seconds=time.perf_counter() - start,
        sampled_between_examples_rss_bytes=peak,
        comparability="Same visible sequences/masks; all-chain CA geometry; pretrained data overlap unknown")
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    Path(args.output).write_text(canonical_json(report), encoding="utf-8")
    print(canonical_json(report["family_macro"]))


if __name__ == "__main__":
    main()
