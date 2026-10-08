import torch

from interface_esm.data.dataset import Sample
from interface_esm.data.interfaces import InterfaceExample
from interface_esm.graph import InterfaceGraph
from interface_esm.local_swap_registration import LocalSwapRegistrationHead
from interface_esm.v14_smoke import (
    EXPECTED_PARAMS,
    module_digest,
    registration_roll,
    trainable_parameters,
)


def test_v14_actual_and_local_swap_arms_are_parameter_identical():
    torch.manual_seed(7)
    actual = LocalSwapRegistrationHead(320, edge_dim=16, hidden_dim=124, mode="actual")
    torch.manual_seed(7)
    local = LocalSwapRegistrationHead(320, edge_dim=16, hidden_dim=124, mode="local_swap")

    assert trainable_parameters(actual) == EXPECTED_PARAMS == 83825
    assert trainable_parameters(local) == EXPECTED_PARAMS
    assert sorted(actual.state_dict()) == sorted(local.state_dict())
    assert module_digest(actual) == module_digest(local)


def test_v14_registration_roll_changes_only_source_geometry_pairing():
    src = torch.tensor([0, 1, 2, 1, 3, 4], dtype=torch.long)
    dst = torch.tensor([0, 0, 0, 1, 1, 1], dtype=torch.long)
    edge_features = torch.arange(24, dtype=torch.float32).reshape(6, 4)
    graph = InterfaceGraph(torch.stack((src, dst)), edge_features, n_target=5, n_binder=2)
    graph.validate()
    example = InterfaceExample(
        graph=graph,
        target_tokens=torch.tensor([[0, 1, 2, 3, 4, 5, 6]], dtype=torch.long),
        binder_tokens=torch.tensor([[0, 1, 2, 3]], dtype=torch.long),
        labels=torch.tensor([[0, 1, 2, 3]], dtype=torch.long),
        mask=torch.tensor([True, False]),
    )
    sample = Sample("x", "family", example)

    rolled = registration_roll(sample)

    assert torch.equal(rolled.graph.edge_index[1], dst)
    assert torch.equal(rolled.graph.edge_features, edge_features)
    assert not torch.equal(rolled.graph.edge_index[0], src)
    for receiver in range(2):
        idx = torch.where(dst == receiver)[0]
        assert sorted(rolled.graph.edge_index[0, idx].tolist()) == sorted(src[idx].tolist())
