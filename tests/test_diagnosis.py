"""PURPOSE: Check diagnostic subarchitectures without scientific claims.
BIOLOGICAL MEANING: Masked native identities cannot enter binder-context messages.
INPUT: Synthetic chains and miniature random ESM-2. OUTPUT: software assertions.
SHAPES: backbone [L,3,3], hidden [L,D], features [E,16/33], logits [1,L+2,V].
MATH: zero-gated cross+intra residual is identity; rigid-frame features are invariant.
PREREQUISITES: Pytest, graph degree, missing atoms, pre-update parallel residuals.
SOURCES: https://github.com/facebookresearch/esm ; https://arxiv.org/abs/2105.14491
"""

from dataclasses import replace
import pytest
import torch
from esm.model.esm2 import ESM2
from interface_esm.data.alignment import AlignedChain
from interface_esm.data.pinder import PinderPair
from interface_esm.diagnostic_model import (
    diagnostic_graph,
    graphs_for_pair,
    DiagnosticAdapter,
)
from interface_esm.model import InterfaceESM
from interface_esm.training.diagnostic import DiagnosisConfig, DiagnosticDataset
from interface_esm.data.dataset import pair_to_record, write_manifest
from interface_esm.data.cohort import (
    linked_components, sequence_components, separated_components,
    write_evidence_once,
)


def pair():
    torch.manual_seed(81)
    torch.set_num_threads(1)
    xyz = torch.randn(10, 3, 3)
    c = AlignedChain(
        "ACDEFGHIKL",
        tuple((i, "") for i in range(10)),
        xyz,
        torch.ones(10, 3, dtype=torch.bool),
    )
    return PinderPair(
        "x",
        "xxxx",
        "train",
        "c",
        c,
        replace(c, sequence="MNPQRSTVWY", backbone=xyz + 3),
        ("a", "b"),
    )


@pytest.mark.parametrize("geometry", ["ca", "frames"])
def test_graph_connectivity_and_invariance(geometry):
    p = pair()
    g = graphs_for_pair(p, "knn8", geometry)
    assert int(torch.bincount(g.cross.edge_index[1]).max()) <= 8
    assert not (g.intra.edge_index[0] == g.intra.edge_index[1]).any()
    q, _ = torch.linalg.qr(torch.randn(3, 3))
    if torch.linalg.det(q) < 0:
        q[:, 0] *= -1
    changed = replace(
        p,
        target=replace(p.target, backbone=p.target.backbone @ q + 4),
        binder=replace(p.binder, backbone=p.binder.backbone @ q + 4),
    )
    other = graphs_for_pair(changed, "knn8", geometry)
    for name in ("cross", "intra"):
        a, b = getattr(g, name), getattr(other, name)
        torch.testing.assert_close(a.edge_index, b.edge_index)
        torch.testing.assert_close(
            a.edge_features, b.edge_features, atol=1e-5, rtol=1e-5
        )
    missing = p.target.atom_mask.clone()
    missing[0, 1] = False
    graph = diagnostic_graph(
        replace(p.target, atom_mask=missing), p.binder, "12", geometry
    )
    assert not (graph.edge_index[0] == 0).any()
    far = replace(p.binder, backbone=p.binder.backbone + 100)
    assert diagnostic_graph(p.target, far, "knn8", geometry).edge_index.shape[1] == 0


@pytest.mark.parametrize("scope", ["cross", "intra", "both"])
def test_subarchitecture_zero_gate_gradients_and_no_target_effect_for_intra(scope):
    p = pair()
    g = graphs_for_pair(p, "10", "frames")
    b = ESM2(num_layers=3, embed_dim=32, attention_heads=4).eval()
    a = DiagnosticAdapter(32, scope, "frames")
    m = InterfaceESM(b, a, 1)
    convert = b.alphabet.get_batch_converter()
    bt = convert([("b", p.binder.sequence)])[2]
    bt[0, 2] = b.alphabet.mask_idx
    tt = convert([("t", p.target.sequence)])[2]
    base = b(bt)["logits"].detach()
    logits = m(bt, tt, g)
    torch.testing.assert_close(logits, base, atol=0, rtol=0)
    logits[0, 2, 5].backward()
    assert all(
        x.gate.grad is not None and torch.isfinite(x.gate.grad)
        for x in a.branches.values()
    )
    assert all(x.grad is None for x in b.parameters())
    with torch.no_grad():
        for branch in a.branches.values():
            branch.gate.fill_(0.4)
        assert not torch.allclose(m(bt, tt, g), base)
        if scope == "intra":
            other = tt.clone()
            other[0, 1] = b.alphabet.get_idx("Y")
            torch.testing.assert_close(m(bt, tt, g), m(bt, other, g), atol=0, rtol=0)


def test_masks_fixed_across_connectivity(tmp_path):
    p = pair()
    records = []
    for i, split in enumerate(("train", "val", "test")):
        # No repeated sequences across splits: one split suffices for this mask test.
        if i:
            break
        records.append(pair_to_record(p, ("ta", "bi"), {}))
    path = tmp_path / "manifest.json"
    write_manifest(records, path, metadata={})
    alphabet = ESM2(num_layers=3, embed_dim=32, attention_heads=4).alphabet
    masks = []
    for c in ("8", "10", "12", "knn8"):
        data = DiagnosticDataset(
            path, "train", alphabet, DiagnosisConfig(connectivity=c)
        )
        masks.append(data[0].example.mask)
    assert all(torch.equal(masks[0], m) for m in masks)


def test_components_link_partner_roles():
    p = pair()
    other = replace(p, example_id="y", pdb_id="yyyy", source_hashes=("c", "d"))
    rows = [
        dict(pdb_id="xxxx", cluster_id="c", cluster_id_R="a", cluster_id_L="b"),
        dict(pdb_id="yyyy", cluster_id="d", cluster_id_R="b", cluster_id_L="z"),
    ]
    groups = sequence_components([p.target.sequence, p.binder.sequence])
    c = linked_components([p, other], rows, groups)
    assert c[0] == c[1]


def test_diagnostic_trainer_resume_and_holdout_isolation(tmp_path, monkeypatch):
    from interface_esm.training import diagnostic as d
    from interface_esm.training.trainer import seed_everything

    original = pair()
    records = []
    seqs = [
        ("ACDEFGHIKL", "MNPQRSTVWY"),
        ("CDEFGHIKLM", "NPQRSTVWYA"),
        ("DEFGHIKLMN", "PQRSTVWYAC"),
    ]
    for i, split in enumerate(("train", "val", "test")):
        p = replace(
            original,
            example_id=str(i),
            pdb_id=str(i),
            cluster_id=str(i),
            split=split,
            target=replace(original.target, sequence=seqs[i][0]),
            binder=replace(original.binder, sequence=seqs[i][1]),
            source_hashes=(f"t{i}", f"b{i}"),
        )
        records.append(pair_to_record(p, (f"t{i}", f"b{i}"), {}))
    manifest = tmp_path / "data.json"
    write_manifest(records, manifest, metadata={})

    def tiny(config):
        seed_everything(config.seed)
        b = ESM2(num_layers=3, embed_dim=32, attention_heads=4).eval()
        return InterfaceESM(
            b, DiagnosticAdapter(32, config.scope, config.geometry), config.after_layer
        )

    monkeypatch.setattr(d, "make_model", tiny)
    splits = []
    real_dataset = d.DiagnosticDataset

    def tracked(*args, **kwargs):
        splits.append(args[1])
        return real_dataset(*args, **kwargs)

    monkeypatch.setattr(d, "DiagnosticDataset", tracked)
    config = d.DiagnosisConfig(scope="both", geometry="frames", after_layer=1, epochs=2)
    a = d.fit(manifest, tmp_path / "full", config)
    save = d.save_checkpoint

    def interrupted(*args, **kwargs):
        save(*args, **kwargs)
        if args[5] == 1:
            raise RuntimeError("simulated interruption")

    monkeypatch.setattr(d, "save_checkpoint", interrupted)
    with pytest.raises(RuntimeError, match="simulated"):
        d.fit(manifest, tmp_path / "resumed", config)
    monkeypatch.setattr(d, "save_checkpoint", save)
    b = d.fit(
        manifest, tmp_path / "resumed", config, resume=tmp_path / "resumed/last.pt"
    )
    assert "test" not in splits
    assert a["history"] == b["history"]
    left = torch.load(tmp_path / "full/best.pt", weights_only=True)["adapter"]
    right = torch.load(tmp_path / "resumed/best.pt", weights_only=True)["adapter"]
    for key in left:
        torch.testing.assert_close(left[key], right[key], atol=0, rtol=0)
    for step in a["history"][0]["steps"]:
        assert step["adapter_grad_norm_preclip"] > 0
        assert all(v["gated_update_norm"] == 0 for v in step["branches"].values())


def test_validation_gate_requires_three_consistent_seeds():
    from interface_esm.diagnosis import validation_gate

    good = {"paired_validation": {"delta_nll": -0.1, "ci95": [-0.2, -0.01]}}
    uncertain = {"paired_validation": {"delta_nll": -0.1, "ci95": [-0.2, 0.01]}}
    assert validation_gate([good] * 3)
    assert not validation_gate([good] * 2)
    assert not validation_gate([good, good, uncertain])


def test_no_positive_local_alignment_is_not_homology():
    groups = sequence_components(["A" * 40, "W" * 40])
    assert groups["A" * 40] != groups["W" * 40]


def test_component_filter_excludes_transitive_historical_links_across_roles():
    original = pair()
    sequences = [
        ("A" * 10, "C" * 10), ("D" * 10, "E" * 10),
        ("F" * 10, "G" * 10), ("H" * 10, "I" * 10),
    ]
    pairs = [
        replace(
            original, example_id=str(i), pdb_id=f"p{i}", split="val" if i == 3 else "train",
            target=replace(original.target, sequence=t),
            binder=replace(original.binder, sequence=b),
            source_hashes=(f"target{i}", f"binder{i}"),
        )
        for i, (t, b) in enumerate(sequences)
    ]
    rows = [
        dict(pdb_id="p0", cluster_id="c0", cluster_id_R="link01", cluster_id_L="a"),
        dict(pdb_id="p1", cluster_id="c1", cluster_id_R="b", cluster_id_L="link01",
             ),
        dict(pdb_id="p2", cluster_id="c2", cluster_id_R=None, cluster_id_L="UNDEFINED"),
        dict(pdb_id="p3", cluster_id="c3", cluster_id_R="link13", cluster_id_L="b"),
    ]
    groups = {s: s for pair_ in pairs for s in (pair_.target.sequence, pair_.binder.sequence)}
    kept, ids, rejected, _ = separated_components(pairs, rows, groups, new_count=3)
    assert kept == [2]
    assert {x["id"] for x in rejected} == {"0", "1"}
    assert {x["reason"] for x in rejected} == {"Historical linked component"}
    assert ids[0] == ids[1] == ids[3]
    assert ids[2] != ids[0]


def test_component_filter_excludes_whole_cross_split_family_and_evidence_is_immutable(tmp_path):
    original = pair()
    sequences = [("A" * 10, "C" * 10), ("D" * 10, "E" * 10), ("F" * 10, "G" * 10)]
    pairs = [
        replace(
            original, example_id=str(i), pdb_id=f"p{i}",
            split=("train", "val", "test")[i],
            target=replace(original.target, sequence=t),
            binder=replace(original.binder, sequence=b),
            source_hashes=(f"target{i}", f"binder{i}"),
        )
        for i, (t, b) in enumerate(sequences)
    ]
    rows = [
        dict(pdb_id="p0", cluster_id="c0", cluster_id_R="shared", cluster_id_L=None),
        dict(pdb_id="p1", cluster_id="c1", cluster_id_R=None, cluster_id_L="shared"),
        dict(pdb_id="p2", cluster_id="c2", cluster_id_R="UNDEFINED", cluster_id_L=None),
    ]
    groups = {s: s for pair_ in pairs for s in (pair_.target.sequence, pair_.binder.sequence)}
    kept, ids, rejected, _ = separated_components(pairs, rows, groups, new_count=3)
    assert kept == [2]
    assert {x["id"] for x in rejected} == {"0", "1"}
    assert {x["reason"] for x in rejected} == {"Cross-split linked component"}
    assert ids[0] == ids[1] != ids[2]
    path = tmp_path / "failed_attempt.json"
    write_evidence_once(path, {"retained": 181})
    write_evidence_once(path, {"retained": 181})
    with pytest.raises(FileExistsError):
        write_evidence_once(path, {"retained": 200})
