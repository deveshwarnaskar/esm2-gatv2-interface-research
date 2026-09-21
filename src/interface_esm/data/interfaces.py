"""PURPOSE: Bridge aligned real chains to the unchanged graph/model/loss APIs.
INPUT: PinderPair and ESM alphabet, using CA contacts with a cutoff in Angstrom.
OUTPUT: Graph, unmasked target tokens, masked binder tokens, labels, interface mask.
SHAPES: edges [2,E], features [E,16], tokens [1,L+2], binder mask [Lb].
MATH: Contact(i,j) iff ||CA_target_i - CA_binder_j|| <= cutoff. Build the
existing RBF graph on valid CA coordinates, then map edges back to full residue
indices. Missing atoms never become contacts; sequence positions never collapse.
PREREQUISITES: Gather/index mapping, boolean masks, cross entropy, BOS/EOS tokens.
REFERENCES: https://github.com/facebookresearch/esm ; https://github.com/pinder-org/pinder
GATv2: https://arxiv.org/abs/2105.14491 . This slice adds no new adapter math.
"""
from dataclasses import dataclass
import torch
from ..graph import InterfaceGraph, build_interface_graph
from ..objectives import mask_residues

@dataclass(frozen=True)
class InterfaceExample:
    graph: InterfaceGraph
    target_tokens: torch.Tensor
    binder_tokens: torch.Tensor
    labels: torch.Tensor
    mask: torch.Tensor


def prepare_interface(pair, alphabet, *, cutoff=8.0):
    """Mask all binder CA-interface positions for a deterministic diagnostic.

    This is an explicit CA interface definition, not an all-heavy-atom contact
    benchmark. Full sequence stays in ESM; only valid CA positions form edges.
    No side-chain features or true masked residue identities enter the graph.
    """
    pair.target.validate()
    pair.binder.validate()
    t = pair.target.atom_mask[:, 1].nonzero().flatten()
    b = pair.binder.atom_mask[:, 1].nonzero().flatten()
    if not t.numel() or not b.numel():
        raise ValueError("Both partners require observed CA atoms")
    local = build_interface_graph(pair.target.backbone[t, 1], pair.binder.backbone[b, 1], cutoff=cutoff)
    edges = torch.stack((t[local.edge_index[0]], b[local.edge_index[1]]))
    graph = InterfaceGraph(edges, local.edge_features, len(pair.target.sequence), len(pair.binder.sequence))
    graph.validate()
    mask = torch.zeros(len(pair.binder.sequence), dtype=torch.bool, device=edges.device)
    mask[edges[1]] = True
    if not mask.any():
        raise ValueError("No CA interface at selected cutoff")
    converter = alphabet.get_batch_converter()
    target = converter([("target", pair.target.sequence)])[2].to(edges.device)
    labels = converter([("binder", pair.binder.sequence)])[2].to(edges.device)
    return InterfaceExample(graph, target, mask_residues(labels, mask, alphabet.mask_idx), labels, mask)
