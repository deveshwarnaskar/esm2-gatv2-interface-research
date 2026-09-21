"""PURPOSE: Verify alignment, leakage defenses and one real native-complex path.
INPUT: Synthetic parser cases; optionally pinned original PINDER fixture files.
OUTPUT: Assertions, never estimates of binding or held-out model performance.
SHAPES: Backbone [L,3,3], tokens [1,L+2], logits [1,L+2,V].
MATH: Zero gate yields exactly base logits; masked CE must backpropagate to gate.
PREREQUISITES: pytest fixtures, hashes, PDB numbering, gradients, rigid transforms.
REFERENCES: https://github.com/pinder-org/pinder/tree/ebeb28a2f8411363cef722b7d293c978f7442672/tests/test_data/pinder_data/apo_holo
https://github.com/facebookresearch/esm . Set RUN_REAL_DATA=1 for network-backed
PINDER and pretrained-ESM verification. Downloads go to pytest temporary storage.
"""
from dataclasses import replace
import csv
import gzip
import hashlib
import io
import os
from pathlib import Path
from urllib.request import urlopen
import pytest
import torch
from esm.model.esm2 import ESM2
from interface_esm import CrossInterfaceAdapter, InterfaceESM, load_small_esm2
from interface_esm.graph import InterfaceGraph
from interface_esm.data.alignment import AlignedChain, read_chain
from interface_esm.data.pinder import PinderPair, load_pair
from interface_esm.data.interfaces import prepare_interface
from interface_esm.data.splits import validate_splits
from interface_esm.objectives import masked_loss


def chain(sequence="ACD", offset=0.):
    xyz = torch.zeros(len(sequence), 3, 3)
    xyz[:, :, 0] = torch.arange(len(sequence))[:, None] * 4
    xyz[:, :, 1] = offset
    return AlignedChain(sequence, tuple((i+1, "") for i in range(len(sequence))),
                        xyz, torch.ones(len(sequence), 3, dtype=torch.bool))


def pair():
    return PinderPair("one", "1abc", "train", "cluster1", chain(), chain("EFG", 4.), ("a", "b"))


def test_missing_ca_keeps_sequence_and_edge_indices():
    p = pair()
    p.binder.atom_mask[1, 1] = False
    alphabet = ESM2(num_layers=3, embed_dim=32, attention_heads=4).alphabet
    x = prepare_interface(p, alphabet)
    assert x.labels.shape == (1, 5)
    assert 1 not in x.graph.edge_index[1].tolist()
    assert 2 in x.graph.edge_index[1].tolist()
    assert not x.mask[1]
    assert x.binder_tokens[0, 0] == x.labels[0, 0]
    assert x.binder_tokens[0, -1] == x.labels[0, -1]
    assert torch.all(x.binder_tokens[0, 1:-1][x.mask] == alphabet.mask_idx)


def test_parser_explicit_missing_residue_and_insertion_code(tmp_path):
    lines = []
    for serial, (num, ins, name) in enumerate([(7, " ", "ALA"), (7, "A", "CYS")], 1):
        lines.append(f"ATOM  {serial:5d}  CA  {name} A{num:4d}{ins}   {float(serial):8.3f}{0.:8.3f}{0.:8.3f}  1.00  0.00           C  ")
    path = tmp_path / "chain.pdb"
    path.write_text("\n".join(lines) + "\nEND\n")
    observed = read_chain(path, "A")
    assert observed.sequence == "AC"
    assert observed.residue_ids == ((7, ""), (7, "A"))
    assert not observed.atom_mask[:, 0].any()
    full = read_chain(path, "A", sequence="AGC", residue_ids=((7, ""), (8, ""), (7, "A")))
    assert not full.atom_mask[1].any()
    assert full.sequence_scope == "explicit_full_sequence"
    with pytest.raises(ValueError, match="mismatch"):
        read_chain(path, "A", sequence="CC", residue_ids=observed.residue_ids)
    with pytest.raises(ValueError, match="both"):
        read_chain(path, "A", sequence="AC")
    with pytest.raises(ValueError, match="mapping"):
        read_chain(path, "A", sequence="AA", residue_ids=((7, ""), (7, "")))


def test_empty_interface_fails():
    p = pair()
    p.binder.backbone.add_(100)
    alphabet = ESM2(num_layers=3, embed_dim=32, attention_heads=4).alphabet
    with pytest.raises(ValueError, match="No CA interface"):
        prepare_interface(p, alphabet)


def test_global_transform_preserves_real_data_bridge():
    p = pair()
    alphabet = ESM2(num_layers=3, embed_dim=32, attention_heads=4).alphabet
    before = prepare_interface(p, alphabet)
    rotation = torch.tensor([[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]])
    moved = replace(p, target=replace(p.target, backbone=p.target.backbone @ rotation + 17),
                    binder=replace(p.binder, backbone=p.binder.backbone @ rotation + 17))
    after = prepare_interface(moved, alphabet)
    assert torch.equal(before.graph.edge_index, after.graph.edge_index)
    torch.testing.assert_close(before.graph.edge_features, after.graph.edge_features)


def test_split_checks_cross_role_homology_and_duplicates():
    a = pair()
    b = replace(a, example_id="two", pdb_id="2def", split="val", cluster_id="cluster2",
                target=chain("HIK"), binder=chain("LMN"), source_hashes=("c", "d"))
    validate_splits([a, b], {"one": ("g1", "g2"), "two": ("g3", "g4")})
    with pytest.raises(ValueError, match="homology"):
        validate_splits([a, b], {"one": ("g1", "g2"), "two": ("g3", "g1")})
    with pytest.raises(ValueError, match="Duplicate"):
        validate_splits([a, a], {"one": ("g1", "g2")})
    with pytest.raises(ValueError, match="diagnostic"):
        validate_splits([replace(a, split="diagnostic")], {})
    for changed in (replace(b, pdb_id=a.pdb_id), replace(b, binder=a.target),
                    replace(b, cluster_id=a.cluster_id), replace(b, source_hashes=("a", "d"))):
        with pytest.raises(ValueError, match="leakage"):
            validate_splits([a, changed], {"one": ("g1", "g2"), "two": ("g3", "g4")})


def test_loader_rejects_path_traversal(tmp_path):
    with pytest.raises(ValueError, match="basenames"):
        load_pair(dict(id="x", pdb_id="1abc", holo_R_pdb="../x", holo_L_pdb="y"), tmp_path)


@pytest.mark.skipif(os.getenv("RUN_REAL_DATA") != "1", reason="Opt-in original PINDER files and pretrained ESM")
def test_real_pinder_to_pretrained_logits_and_objective(tmp_path):
    torch.set_num_threads(1)
    torch.manual_seed(7)
    base = "https://raw.githubusercontent.com/pinder-org/pinder/ebeb28a2f8411363cef722b7d293c978f7442672/tests/test_data/pinder_data/apo_holo/"
    with urlopen(base + "index.1.csv.gz", timeout=60) as response:
        index = gzip.decompress(response.read()).decode()
    row = next(r for r in csv.DictReader(io.StringIO(index)) if r["id"] == "1ldt__A1_P00761--1ldt__B1_P80424")
    expected = ("b4baab72f0f118a4402c595cb90a678f4fae3389f8476c175dcb1a5ae4466429",
                "173d82ff4fda6ba1ddbdbb03bac7c9ae12dea34f213d62c105066958399942a3")
    for column, digest in zip(("holo_R_pdb", "holo_L_pdb"), expected):
        with urlopen(base + "pdbs/" + row[column] + ".gz", timeout=60) as response:
            raw = response.read()
        assert hashlib.sha256(raw).hexdigest() == digest
        (tmp_path / (row[column] + ".gz")).write_bytes(raw)
    p = load_pair(row, tmp_path)
    assert p.split == "diagnostic"  # upstream small fixture has no assigned split
    backbone, alphabet = load_small_esm2()
    x = prepare_interface(p, alphabet)
    model = InterfaceESM(backbone, CrossInterfaceAdapter(backbone.embed_dim), after_layer=3)
    model.train()
    with torch.no_grad():
        plain = backbone(x.binder_tokens)["logits"]
        initial = model(x.binder_tokens, x.target_tokens, x.graph)
    torch.testing.assert_close(initial, plain, rtol=0, atol=0)
    loss = masked_loss(model(x.binder_tokens, x.target_tokens, x.graph), x.labels, x.mask)
    loss.backward()
    assert torch.isfinite(loss)
    assert model.adapter.gate.grad.abs() > 0
    assert all(p.grad is None for p in backbone.parameters())
    with torch.no_grad():
        model.adapter.gate.fill_(0.5)
        conditioned = model(x.binder_tokens, x.target_tokens, x.graph)
    assert (conditioned - initial).abs().max() > 1e-5
    # Keep exactly the same sequences and masks; removing geometry must change
    # the open-gate result. This is a wiring check, not counterfactual training.
    empty = InterfaceGraph(x.graph.edge_index[:, :0], x.graph.edge_features[:0],
                           x.graph.n_target, x.graph.n_binder)
    with torch.no_grad():
        without_edges = model(x.binder_tokens, x.target_tokens, empty)
    torch.testing.assert_close(without_edges, plain, rtol=0, atol=0)
    assert (conditioned - without_edges).abs().max() > 1e-5
    print(f"real PINDER: target={len(p.target.sequence)}, binder={len(p.binder.sequence)}, "
          f"edges={x.graph.edge_index.shape[1]}, masked={x.mask.sum().item()}, loss={loss.item():.6f}")


def test_alignment_rejects_nonfinite_and_wrong_shapes():
    c = chain()
    with pytest.raises(ValueError, match="Backbone"):
        replace(c, backbone=torch.zeros(3, 3)).validate()
    with pytest.raises(ValueError, match="boolean"):
        replace(c, atom_mask=c.atom_mask.float()).validate()
    c.backbone[0, 0, 0] = float("nan")
    with pytest.raises(ValueError, match="Finite"):
        c.validate()


def test_missing_all_ca_is_not_zero_coordinate_contact():
    p = pair()
    p.target.atom_mask[:, 1] = False
    alphabet = ESM2(num_layers=3, embed_dim=32, attention_heads=4).alphabet
    with pytest.raises(ValueError, match="observed CA"):
        prepare_interface(p, alphabet)
