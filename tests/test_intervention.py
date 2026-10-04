from dataclasses import replace
import torch
import pytest

from interface_esm.baselines import AA_ORDER
from interface_esm.data.alignment import AlignedChain
from interface_esm.data.pinder import PinderPair
from interface_esm.intervention import score_target_pose_intervention
from interface_esm.proteinmpnn import ProteinMPNNConditional


def _chain(sequence, offset=0.0):
    n = len(sequence)
    ca = torch.stack((torch.arange(n, dtype=torch.float32) + offset,
                      torch.zeros(n), torch.zeros(n)), dim=1)
    backbone = torch.stack((ca + torch.tensor([-0.4, 0.0, 0.0]),
                            ca,
                            ca + torch.tensor([0.4, 0.0, 0.0])), dim=1)
    mask = torch.ones(n, 3, dtype=torch.bool)
    return AlignedChain(sequence, tuple((i + 1, "") for i in range(n)), backbone, mask)


def _pair(target_offset=0.0, binder_offset=5.0):
    target = _chain("AC", target_offset)
    binder = _chain("DEG", binder_offset)
    return PinderPair("x", "1abc", "train", "fam", target, binder, ("t", "b"))


def test_ca_proteinmpnn_strict_binder_only_tensors_ignore_target():
    runner = ProteinMPNNConditional.__new__(ProteinMPNNConditional)
    runner.device = "cpu"
    mask = torch.tensor([False, True, False])
    p1 = _pair(target_offset=0.0)
    p2 = replace(p1, target=_chain("WY", 100.0))
    tensors1 = runner.tensors(p1, mask, include_target=False)
    tensors2 = runner.tensors(p2, mask, include_target=False)
    for a, b in zip(tensors1, tensors2):
        torch.testing.assert_close(a, b, rtol=0, atol=0)
    x, seq, valid, hidden, residue_idx, chain = tensors1
    assert x.shape == (1, 3, 3)
    assert seq.shape == valid.shape == hidden[None].shape == residue_idx.shape == chain.shape
    assert seq[0, 1].item() == 20
    assert chain.unique().tolist() == [1]


def test_intervention_uses_same_native_labels_and_reports_pose_delta():
    native = _pair(target_offset=0.0)
    wrong = replace(native, target=_chain(native.target.sequence, 8.0))
    mask = torch.tensor([True, False, True])

    def fake_runner(pair, binder_mask, *, include_target=True):
        m = int(binder_mask.sum())
        logits = torch.zeros(m, 20)
        score = float(pair.target.backbone[:, 1, 0].mean()) if include_target else 0.0
        native_idx = torch.tensor([AA_ORDER.index(a) for a in pair.binder.sequence])[binder_mask]
        logits[torch.arange(m), native_idx] = score
        return logits.log_softmax(-1)

    result = score_target_pose_intervention(fake_runner, native, wrong, mask)
    assert result.positions.tolist() == [0, 2]
    assert result.native_index.tolist() == [AA_ORDER.index("D"), AA_ORDER.index("G")]
    torch.testing.assert_close(result.delta_pose, result.delta_plus - result.delta_minus)
    assert torch.all(result.delta_pose < 0)


def test_intervention_rejects_changed_binder_backbone():
    native = _pair()
    moved_binder = replace(native.binder, backbone=native.binder.backbone + 1.0)
    wrong = replace(native, binder=moved_binder, target=_chain(native.target.sequence, 8.0))
    with pytest.raises(ValueError, match="Binder backbone changed"):
        score_target_pose_intervention(lambda *args, **kwargs: None,
                                       native, wrong, torch.tensor([True, False, False]))


def test_intervention_rejects_target_internal_deformation():
    native = _pair()
    moved = _chain(native.target.sequence, 8.0)
    deformed_backbone = moved.backbone.clone()
    deformed_backbone[1, 1, 1] += 0.25
    wrong = replace(native, target=replace(moved, backbone=deformed_backbone))
    with pytest.raises(ValueError, match="Target internal geometry changed"):
        score_target_pose_intervention(lambda *args, **kwargs: None,
                                       native, wrong, torch.tensor([True, False, False]))


def test_intervention_rejects_unchanged_target_pose():
    native = _pair()
    with pytest.raises(ValueError, match="Target pose did not change"):
        score_target_pose_intervention(lambda *args, **kwargs: None,
                                       native, native, torch.tensor([True, False, False]))


def test_intervention_rejects_pair_identity_change():
    native = _pair()
    wrong = replace(native, example_id="other",
                    target=_chain(native.target.sequence, 8.0))
    with pytest.raises(ValueError, match="example_id"):
        score_target_pose_intervention(lambda *args, **kwargs: None,
                                       native, wrong, torch.tensor([True, False, False]))


def test_intervention_rejects_extra_probability_rows():
    native = _pair()
    wrong = replace(native, target=_chain(native.target.sequence, 8.0))
    mask = torch.tensor([True, False, False])

    def bad_runner(pair, binder_mask, *, include_target=True):
        return torch.zeros(2, 20).log_softmax(-1)

    with pytest.raises(ValueError, match="exactly M matched"):
        score_target_pose_intervention(bad_runner, native, wrong, mask)
