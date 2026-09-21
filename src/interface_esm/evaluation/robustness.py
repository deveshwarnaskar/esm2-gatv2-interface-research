"""PURPOSE: Controlled geometric sensitivity with sequences/masks held fixed.
BIOLOGICAL MEANING: Moving a partner changes its proposed docking pose; a common
rigid transform does not. These perturbations are NOT matched plausible decoys.
INPUT: ComplexDataset plus binder translation magnitude in Angstroms.
OUTPUT: A transform rebuilding the same CA/RBF graph for each Sample.
SHAPES: Coordinates [Nt,3]/[Nb,3], graph [2,E']; original mask [Nb] is unchanged.
MATH: X_b'=X_b+[shift,0,0]; d_ji=||X_tj-X_bi'||. Missing CA rows stay excluded.
PREREQUISITES: Rigid transformations, causal software interventions, fixed masks.
SOURCES: https://github.com/pinder-org/pinder ; geometry conventions:
https://github.com/dauparas/ProteinMPNN/blob/main/protein_mpnn_utils.py
"""
from dataclasses import replace
import torch
from ..graph import InterfaceGraph, build_interface_graph


def translation_transform(dataset, shift, *, cutoff=8.0):
    """Rebuild graph only; never reselect easier residues after the perturbation."""
    pairs = {p.example_id: p for p in dataset.pairs}
    def transform(sample):
        pair = pairs[sample.example_id]
        t = pair.target.atom_mask[:, 1].nonzero().flatten()
        b = pair.binder.atom_mask[:, 1].nonzero().flatten()
        xyz_t = pair.target.backbone[t, 1]
        xyz_b = pair.binder.backbone[b, 1] + torch.tensor([shift, 0., 0.])
        local = build_interface_graph(xyz_t, xyz_b, cutoff=cutoff)
        graph = InterfaceGraph(torch.stack((t[local.edge_index[0]], b[local.edge_index[1]])),
            local.edge_features, len(pair.target.sequence), len(pair.binder.sequence))
        if getattr(dataset, "geometry", "ca") == "frames":
            from ..geometry import with_local_frames
            shifted = replace(pair.binder, backbone=pair.binder.backbone +
                              torch.tensor([shift, 0., 0.]))
            graph = with_local_frames(graph, pair.target, shifted)
        return replace(sample.example, graph=graph.to(sample.example.labels.device))
    return transform
