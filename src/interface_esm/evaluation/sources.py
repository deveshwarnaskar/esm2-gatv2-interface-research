"""PURPOSE: Evaluate available apo/predicted conformations in a shared holo pose.
BIOLOGICAL MEANING: Monomer coordinates have arbitrary poses. Native-assisted
superposition tests conformation sensitivity; it is NOT blind docking evaluation.
INPUT: Original pair and alternate PINDER monomer files; locked masks/sequences.
OUTPUT: Rebuilt graphs, matched-subset metrics, alignment/exclusion provenance.
SHAPES: Native/alternate backbone [L,3,3]; CA alignment arrays [K,3], K>=3.
MATH: Kabsch R=U diag(1,1,det(U V^T)) V^T minimizes ||A R-B||^2 after centering.
Residue correspondence uses unique local sequence alignment, >=90% identity and
>=80% native-sequence coverage. Missing mapped atoms never create graph edges.
PREREQUISITES: Sequence correspondence, SVD, coordinate frames, matched subsets.
SOURCES: https://github.com/pinder-org/pinder ; Kabsch:
https://doi.org/10.1107/S0567739476001873
"""
from dataclasses import replace
from pathlib import Path
import torch
from Bio.Align import PairwiseAligner, substitution_matrices
from ..data.alignment import AlignedChain, read_chain
from ..data.curation import download, PDB_BASE
from ..graph import InterfaceGraph, build_interface_graph


def align_to_holo(native, alternate):
    """Retain native sequence indices; reject ambiguous/mismatched alignments."""
    aligner = PairwiseAligner(mode="local", substitution_matrix=substitution_matrices.load("BLOSUM62"),
                              open_gap_score=-10, extend_gap_score=-.5)
    alignments = iter(aligner.align(native.sequence, alternate.sequence))
    alignment = next(alignments)
    if next(alignments, None) is not None:
        raise ValueError("Ambiguous alternate-to-native sequence mapping")
    ni, ai = [], []
    for (n0, n1), (a0, a1) in zip(*alignment.aligned):
        ni.extend(range(n0, n1))
        ai.extend(range(a0, a1))
    if len(ni)/len(native.sequence) < .8:
        raise ValueError("Insufficient native sequence coverage")
    same = [native.sequence[n] == alternate.sequence[a] for n, a in zip(ni, ai)]
    if sum(same)/len(same) < .9:
        raise ValueError("Alternate sequence identity below 90%")
    ni, ai = torch.tensor(ni), torch.tensor(ai)
    use = native.atom_mask[ni, 1] & alternate.atom_mask[ai, 1]
    if use.sum() < 3:
        raise ValueError("Need >=3 aligned CA atoms")
    source, target = alternate.backbone[ai[use], 1].double(), native.backbone[ni[use], 1].double()
    sc, tc = source.mean(0), target.mean(0)
    u, singular, vh = torch.linalg.svd((source-sc).T @ (target-tc))
    if singular[1] < 1e-8:
        raise ValueError("Degenerate collinear alignment")
    correction = torch.eye(3, dtype=torch.float64)
    correction[-1, -1] = torch.linalg.det(u @ vh)
    rotation = u @ correction @ vh
    xyz = torch.zeros_like(native.backbone)
    mask = torch.zeros_like(native.atom_mask)
    xyz[ni] = ((alternate.backbone[ai].double()-sc) @ rotation + tc).float()
    mask[ni] = alternate.atom_mask[ai]
    xyz[~mask] = 0
    aligned = AlignedChain(native.sequence, native.residue_ids, xyz, mask, native.sequence_scope)
    rmsd = ((source-sc) @ rotation + tc-target).square().sum(-1).mean().sqrt().item()
    return aligned, dict(n_aligned_ca=int(use.sum()), fitted_ca_rmsd=rmsd,
                         native_coverage=len(ni)/len(native.sequence), identity=sum(same)/len(same))


def alternate_pair(pair, row, cache, source):
    """Use both available monomers; absent one stays holo and is labeled hybrid."""
    if source not in {"apo", "predicted"}:
        raise ValueError("source must be apo or predicted")
    chains, report = {}, {}
    count = 0
    for role, side in (("target", "R"), ("binder", "L")):
        native = getattr(pair, role)
        name = row.get(f"{source}_{side}_pdb", "")
        if not name:
            chains[role] = native
            report[role] = dict(source="holo fallback: alternate absent")
            continue
        if Path(name).name != name or "/" in name or "\\" in name:
            raise ValueError("Invalid alternate filename")
        path = Path(cache)/name
        sha = download(PDB_BASE+name, path)
        ids = {line[21] for line in path.read_text().splitlines() if line.startswith("ATOM  ")}
        if len(ids) != 1:
            raise ValueError("Expected one chain in alternate monomer")
        alternate = read_chain(path, next(iter(ids)))
        chains[role], stats = align_to_holo(native, alternate)
        report[role] = dict(source=source, url=PDB_BASE+name, sha256=sha, **stats)
        count += 1
    if not count:
        raise ValueError("No alternate monomers available")
    return replace(pair, **chains), dict(partners_replaced=count, native_assisted_pose=True, **report)


def graph_for_pair(pair, cutoff=8.):
    t = pair.target.atom_mask[:, 1].nonzero().flatten()
    b = pair.binder.atom_mask[:, 1].nonzero().flatten()
    if not t.numel() or not b.numel():
        raise ValueError("No valid CA positions")
    local = build_interface_graph(pair.target.backbone[t, 1], pair.binder.backbone[b, 1], cutoff=cutoff)
    return InterfaceGraph(torch.stack((t[local.edge_index[0]], b[local.edge_index[1]])),
        local.edge_features, len(pair.target.sequence), len(pair.binder.sequence))


def main():
    """Evaluate every trained GATv2 seed on the same eligible alternate subsets."""
    import argparse
    import json
    from esm.data import Alphabet
    from ..data.dataset import ComplexDataset, make_loader, canonical_json
    from ..training.trainer import TrainConfig, make_model, backbone_digest
    from .runner import evaluate
    from .metrics import paired_difference, aggregate
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--runs", required=True)
    parser.add_argument("--cache", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    if Path(args.output).exists():
        raise FileExistsError("Source evaluation output exists")
    torch.set_num_threads(1)
    data = ComplexDataset(args.manifest, "test", Alphabet.from_architecture("ESM-1b"))
    experiment = json.loads((Path(args.runs)/"results.json").read_text())
    if experiment["manifest_sha256"] != data.manifest_sha:
        raise ValueError("Manifest differs from original experiment")
    report = dict(manifest_sha256=data.manifest_sha,
        caveat="Native-assisted monomer superposition; not blind docking. Hybrid sources explicitly labeled.", sources={})
    for source in ("apo", "predicted"):
        graphs, exclusions, provenance = {}, [], {}
        for pair, record in zip(data.pairs, data.records):
            try:
                alternate, details = alternate_pair(pair, record["provenance"]["official_row"], args.cache, source)
                graphs[pair.example_id] = graph_for_pair(alternate)
                provenance[pair.example_id] = details
            except (ValueError, OSError) as error:
                exclusions.append(dict(example_id=pair.example_id, reason=str(error)))
        selected = [data[i] for i in range(len(data)) if data[i].example_id in graphs]
        result = dict(provenance=provenance, exclusions=exclusions, n_examples=len(selected), runs=[])
        for run in experiment["runs"]:
            if run["config"]["attention"] != "gatv2" or not selected:
                continue
            config = TrainConfig(**run["config"])
            if config.geometry != "ca":
                raise ValueError("This source-shift runner currently supports CA checkpoints only")
            checkpoint = torch.load(Path(args.runs)/f"gatv2-{config.seed}"/"best.pt", map_location="cpu", weights_only=True)
            model = make_model(config)
            if checkpoint["backbone_sha"] != backbone_digest(model.backbone):
                raise ValueError("Backbone changed since training")
            model.adapter.load_state_dict(checkpoint["adapter"])
            def transform(sample):
                return replace(sample.example, graph=graphs[sample.example_id].to(config.device))
            alternate_metrics = evaluate(model, make_loader(selected), model.backbone.alphabet,
                                         device=config.device, transform=transform)
            native = [r for r in run["test"]["rows"] if r["example_id"] in graphs]
            result["runs"].append(dict(seed=config.seed, alternate=alternate_metrics,
                native_matched_subset=aggregate(native), paired_vs_native=paired_difference(alternate_metrics["rows"], native)))
            del model
        report["sources"][source] = result
        Path(args.output).write_text(canonical_json(report), encoding="utf-8")
        print(f"{source}: {len(selected)} aligned, {len(exclusions)} excluded", flush=True)


if __name__ == "__main__":
    main()
