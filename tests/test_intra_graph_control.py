import torch
from interface_esm.diagnostic_model import GraphPair
from interface_esm.graph import InterfaceGraph
from interface_esm.training.diagnostic import DiagnosisConfig, cycle_intra_sources

def test_cycle_preserves_receiving_degrees_and_features_but_changes_sources():
    cross=InterfaceGraph(torch.tensor([[0,1],[0,2]]),torch.ones(2,16),2,4)
    intra=InterfaceGraph(torch.tensor([[0,2,1,3],[1,1,2,0]]),
                         torch.arange(64,dtype=torch.float32).reshape(4,16),4,4)
    native=GraphPair(cross,intra)
    shifted=cycle_intra_sources(native,'example-1')
    assert torch.equal(shifted.intra.edge_index[1],native.intra.edge_index[1])
    assert torch.equal(shifted.intra.edge_features,native.intra.edge_features)
    assert not torch.equal(shifted.intra.edge_index[0],native.intra.edge_index[0])
    assert torch.equal(torch.bincount(shifted.intra.edge_index[0],minlength=4).sort().values,
                       torch.bincount(native.intra.edge_index[0],minlength=4).sort().values)

def test_control_is_restricted_to_intra_native_ca_graph():
    config=DiagnosisConfig(factorized_mode='intra',intra_graph_control='source_cycle')
    config.validate()
    try:
        DiagnosisConfig(factorized_mode='pose',intra_graph_control='source_cycle').validate()
    except ValueError:
        pass
    else:
        raise AssertionError('Invalid pose control accepted')
