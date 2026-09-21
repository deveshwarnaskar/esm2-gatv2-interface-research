"""PURPOSE: Verify deterministic manifests, masks, metrics and resumed learning.
BIOLOGICAL MEANING: Synthetic examples check software only, not model efficacy.
INPUT: Small aligned synthetic chains and real ESM implementation with random weights.
OUTPUT: Assertions for exact resume, data integrity and correct evaluation math.
SHAPES: Backbone [L,3,3], logits [1,L+2,V], canonical scores [M,20].
MATH: Batch CE weights by mask counts; resumed epoch states equal uninterrupted ones.
PREREQUISITES: pytest, fixtures, tensor equality, log probabilities, serialization.
SOURCES: https://github.com/facebookresearch/esm ; https://docs.pytest.org/
"""
import copy
from dataclasses import replace
import json
import math
import os
from pathlib import Path
import pytest
import torch
from esm.model.esm2 import ESM2
from interface_esm.data.alignment import AlignedChain
from interface_esm.data.pinder import PinderPair
from interface_esm.data.dataset import (write_manifest, read_manifest, pair_to_record,
                                       ComplexDataset, make_loader)
from interface_esm.data.curation import sequence_components
from interface_esm.training.trainer import TrainConfig, train
from interface_esm.evaluation.metrics import score_log_probs, aggregate, paired_difference
from interface_esm.evaluation.robustness import translation_transform


@pytest.fixture
def setup(tmp_path):
    torch.set_num_threads(1)
    torch.manual_seed(19)
    backbone = ESM2(num_layers=3, embed_dim=32, attention_heads=4).eval()
    seqs = [("ACDEFG", "HIKLMN"), ("PQRSTV", "WYACDE"), ("FGHIKL", "MNPQRS"),
            ("TVWYAC", "DEFGHI"), ("KLMNPQ", "RSTVWY"), ("ADEFGH", "IKLMNP")]
    records = []
    for i, (target, binder) in enumerate(seqs):
        def chain(sequence, offset):
            xyz = torch.zeros(6, 3, 3)
            xyz[:, :, 0] = torch.arange(6)[:, None]*3
            xyz[:, :, 1] = offset
            return AlignedChain(sequence, tuple((j, "") for j in range(6)), xyz,
                                torch.ones(6, 3, dtype=torch.bool))
        p = PinderPair(str(i), f"pdb{i}", ("train", "train", "val", "val", "test", "test")[i],
            f"cluster{i}", chain(target, 0), chain(binder, 4), (f"hash{i}a", f"hash{i}b"))
        records.append(pair_to_record(p, (f"group{i}a", f"group{i}b"), dict(source="synthetic test")))
    path = tmp_path/"manifest.json"
    write_manifest(records, path, metadata=dict(purpose="synthetic software test"))
    return path, backbone


def test_manifest_integrity_and_no_overwrite(setup):
    path, _ = setup
    doc = read_manifest(path)
    with pytest.raises(FileExistsError):
        write_manifest(doc["payload"]["records"], path, metadata={})
    doc["payload"]["records"][0]["target"]["sequence"] = "AAAAAA"
    path.write_text(json.dumps(doc))
    with pytest.raises(ValueError, match="checksum"):
        read_manifest(path)


def test_masks_and_loader_order_are_reproducible(setup):
    path, backbone = setup
    a = ComplexDataset(path, "train", backbone.alphabet, mask_fraction=.5)
    b = ComplexDataset(path, "train", backbone.alphabet, mask_fraction=.5)
    for i in range(len(a)):
        assert torch.equal(a[i].example.binder_tokens, b[i].example.binder_tokens)
    order1 = [[x.example_id for x in batch] for batch in make_loader(a, 1, shuffle=True, seed=3)]
    order2 = [[x.example_id for x in batch] for batch in make_loader(b, 1, shuffle=True, seed=3)]
    assert order1 == order2
    shifted = translation_transform(a, 100)(a[0])
    assert shifted.graph.edge_index.numel() == 0
    assert torch.equal(shifted.mask, a[0].example.mask)
    assert torch.equal(shifted.binder_tokens, a[0].example.binder_tokens)


def test_metrics_and_paired_family_aggregation():
    probabilities = torch.ones(2, 20)/20
    result = score_log_probs(probabilities.log(), torch.tensor([0, 1]))
    assert result["nll"] == pytest.approx(math.log(20))
    assert result["perplexity"] == pytest.approx(20)
    a = dict(result, example_id="a", family="f", positions=[0, 1])
    b = dict(result, example_id="b", family="g", positions=[2, 3], nll=2.)
    overall = aggregate([a, b])
    assert overall["family_macro"]["nll"] == pytest.approx((math.log(20)+2)/2)
    improved = [dict(a, nll=a["nll"]-.2), dict(b, nll=b["nll"]-.2)]
    paired = paired_difference(improved, [a, b])
    assert paired["delta_nll"] == pytest.approx(-.2)
    assert paired["ci95"] == pytest.approx([-.2, -.2])
    with pytest.raises(ValueError, match="mask mismatch"):
        paired_difference([dict(a, positions=[5, 6]), b], [a, b])
    with pytest.raises(ValueError, match="Duplicate"):
        paired_difference([a, a], [a, b])


def test_real_optimizer_resume_is_exact(setup, tmp_path):
    path, backbone = setup
    cfg = TrainConfig(backbone="random_test", after_layer=1, hidden_dim=8, epochs=2)
    full, _ = train(path, tmp_path/"full", cfg, backbone=copy.deepcopy(backbone))
    train(path, tmp_path/"resume", replace(cfg, epochs=1), backbone=copy.deepcopy(backbone))
    resumed, _ = train(path, tmp_path/"resume", cfg, resume=tmp_path/"resume/last.pt",
                       backbone=copy.deepcopy(backbone))
    for a, b in zip(full.adapter.parameters(), resumed.adapter.parameters()):
        torch.testing.assert_close(a, b, rtol=0, atol=0)
    assert all(p.grad is None for p in full.backbone.parameters())
    assert full.adapter.gate.item() != 0
    with pytest.raises(ValueError, match="mismatch"):
        train(path, tmp_path/"resume", replace(cfg, epochs=3, seed=8),
              resume=tmp_path/"resume/last.pt", backbone=copy.deepcopy(backbone))


def test_sequence_groups_are_role_independent():
    seqs = ["ACDEFGHIKLMNPQRSTVWY", "ACDEFGHIKLMNPQRSTVWA", "GGGGGGGGGGGGGGGGGGG"]
    groups = sequence_components(seqs)
    assert groups[seqs[0]] == groups[seqs[1]]
    assert groups[seqs[0]] != groups[seqs[2]]
    assert sequence_components(list(reversed(seqs))) == groups


def test_alternate_alignment_recovers_common_frame():
    from interface_esm.evaluation.sources import align_to_holo
    torch.manual_seed(7)
    seq = "ACDEFGHIKLMNPQRSTVWY"
    native = AlignedChain(seq, tuple((i, "") for i in range(len(seq))),
                          torch.randn(len(seq), 3, 3), torch.ones(len(seq), 3, dtype=torch.bool))
    rotation = torch.tensor([[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]])
    alternate = replace(native, backbone=native.backbone @ rotation + 17.)
    aligned, info = align_to_holo(native, alternate)
    torch.testing.assert_close(aligned.backbone, native.backbone, atol=2e-6, rtol=2e-6)
    assert info["fitted_ca_rmsd"] < 2e-6


@pytest.mark.skipif(not os.getenv("PROTEINMPNN_DIR"), reason="Official external source/weights opt-in")
def test_official_proteinmpnn_cannot_read_masked_native_labels(setup):
    from interface_esm.proteinmpnn import ProteinMPNNConditional
    path, backbone = setup
    root = Path(os.environ["PROTEINMPNN_DIR"])
    runner = ProteinMPNNConditional(root/"protein_mpnn_utils.py", root/"v_48_020.pt")
    data = ComplexDataset(path, "test", backbone.alphabet, mask_fraction=.5)
    pair, mask = data.pairs[0], data[0].example.mask
    altered = list(pair.binder.sequence)
    for i in mask.nonzero().flatten().tolist():
        altered[i] = "A" if altered[i] != "A" else "C"
    changed = replace(pair, binder=replace(pair.binder, sequence="".join(altered)))
    torch.testing.assert_close(runner(pair, mask), runner(changed, mask), rtol=0, atol=0)


def test_seed_summary_is_metric_average_not_ensemble():
    from interface_esm.evaluation.metrics import summarize_seeds
    base = [dict(example_id="a", family="f", positions=[0], n_masked=1,
                 nll=2., top1=0., top5=1., true_log_probs=[-2.])]
    runs = [{"rows": [dict(base[0], nll=n)]} for n in (1., 3.)]
    summary = summarize_seeds(runs, base)
    assert summary["metrics"]["family_macro"]["nll"] == 2.
    assert summary["paired_vs_base"]["delta_nll"] == 0.
    assert summary["seed_nll_std"] == pytest.approx(2**.5)
