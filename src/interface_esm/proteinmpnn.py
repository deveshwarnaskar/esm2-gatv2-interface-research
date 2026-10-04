"""PURPOSE: Execute the real official CA-ProteinMPNN baseline, without vendoring it.
BIOLOGICAL MEANING: Infer masked binder amino acids from both chains' CA backbones
and visible sequence. This sees intra-chain geometry absent from CIGAT's graph.
INPUT: Trusted local upstream source/checkpoint, aligned pair, binder mask [Nb].
OUTPUT: Canonical log probabilities [M,20] for M masked binder positions.
SHAPES: Official X [1,Nt+Nb,3], S/mask/chain labels [1,Nt+Nb], order [1,Nt+Nb].
MATH: For each queried i, decode all visible residues before i and all OTHER
masked residues after i. Their native identities are also replaced by X. Normalize
the first 20 official logits; do not report ordinary autoregressive sequence NLL.
PREREQUISITES: Autoregressive order, conditional probability, information matching.
SOURCES: Dauparas et al. https://doi.org/10.1126/science.add2187
https://github.com/dauparas/ProteinMPNN/blob/8907e6671bfbfc92303b5f79c4b5e6ce47cdef57/protein_mpnn_utils.py
Original weights: ca_model_weights/v_48_020.pt at the same commit.
This is CA-only v_48_020, NOT the full N/CA/C/O or soluble ProteinMPNN model.
"""
import hashlib
import importlib.util
from pathlib import Path
import torch
from .baselines import AA_ORDER


class ProteinMPNNConditional:
    """Load user-selected trusted upstream Python; record both file hashes."""
    def __init__(self, source, checkpoint, device="cpu"):
        source, checkpoint = Path(source), Path(checkpoint)
        spec = importlib.util.spec_from_file_location("official_proteinmpnn", source)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        weights = torch.load(checkpoint, map_location="cpu", weights_only=True)
        self.model = module.ProteinMPNN(num_letters=21, node_features=128, edge_features=128,
            hidden_dim=128, num_encoder_layers=3, num_decoder_layers=3,
            k_neighbors=weights["num_edges"], augment_eps=0., ca_only=True).to(device)
        self.model.load_state_dict(weights["model_state_dict"])
        self.model.requires_grad_(False).eval()
        self.device = device
        self.provenance = dict(source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
            checkpoint_sha256=hashlib.sha256(checkpoint.read_bytes()).hexdigest(),
            model="CA-ProteinMPNN v_48_020", decoding="visible-first, query-next, remaining-masked-last",
            geometry="both partners CA coordinates, including intra-chain geometry")

    def tensors(self, pair, binder_mask, *, include_target=True):
        """Build official inputs, replacing EVERY hidden native token by X=20.

        ``include_target=False`` is the strict binder-only intervention: target
        coordinates, target sequence and target chain labels are absent rather than
        merely zeroed or moved far away.
        """
        nt, nb = len(pair.target.sequence), len(pair.binder.sequence)
        if binder_mask.dtype != torch.bool or binder_mask.shape != (nb,) or not binder_mask.any():
            raise ValueError("Nonempty boolean binder mask required")
        if include_target:
            x = torch.cat((pair.target.backbone[:, 1], pair.binder.backbone[:, 1]))[None].to(self.device)
            valid = torch.cat((pair.target.atom_mask[:, 1], pair.binder.atom_mask[:, 1]))[None].to(self.device).float()
            seq_text = pair.target.sequence + pair.binder.sequence
            hidden = torch.cat((torch.zeros(nt, dtype=torch.bool), binder_mask.cpu())).to(self.device)
            residue_idx = torch.arange(nt+nb, device=self.device)[None]
            residue_idx[:, nt:] += 200
            chain = torch.ones((1, nt+nb), dtype=torch.long, device=self.device)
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
            log_probs = self.model(x, seq, valid, hidden[None].float(), indices, chain,
                torch.zeros_like(valid), use_input_decoding_order=True, decoding_order=order)
            rows.append(log_probs[0, position, :20].log_softmax(-1))
        return torch.stack(rows)


def main():
    """Evaluate official CA weights on the identical manifest/mask protocol."""
    import argparse
    import time
    import psutil
    from .data.dataset import ComplexDataset, canonical_json
    from .model import load_small_esm2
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
    # Use the same ESM alphabet/mask preprocessing; no ESM forward is performed.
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
        rows=rows, **aggregate(rows), runtime_seconds=time.perf_counter()-start,
        sampled_between_examples_rss_bytes=peak,
        comparability="Same visible sequences/masks; richer all-chain CA geometry; pretrained data overlap unknown")
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    Path(args.output).write_text(canonical_json(report), encoding="utf-8")
    print(canonical_json(report["family_macro"]))


if __name__ == "__main__":
    main()
