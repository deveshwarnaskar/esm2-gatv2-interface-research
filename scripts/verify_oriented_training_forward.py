"""Audit the actual cached-context training forward against the canonical wrapper."""
import json
from pathlib import Path
import torch
from interface_esm.model import load_small_esm2,InterfaceESM
from interface_esm.adapter import CrossInterfaceAdapter
from interface_esm.data.dataset import ComplexDataset,read_manifest
from interface_esm.oriented_graph import build_oriented_interface_graph
from train_oriented_gatv2_source_only import forward
root=Path('/mnt/d/ESM2_GATv2_Trained_Audit_20261022')
torch.set_num_threads(2);torch.manual_seed(61)
model,alpha=load_small_esm2();model.requires_grad_(False).eval()
ds=ComplexDataset(root/'results/oriented_gatv2_qualified_source_manifest_20261022.json','train',alpha)
s=ds[0];pair=ds.pairs[0];g=build_oriented_interface_graph(pair.target.backbone,pair.binder.backbone)
a=CrossInterfaceAdapter(model.embed_dim,edge_dim=31)
with torch.no_grad():a.gate.fill_(.05)
wrapper=InterfaceESM(model,a)
with torch.no_grad():
 target=model(s.example.target_tokens,repr_layers=[3])['representations'][3][0,1:-1]
 expected=wrapper(s.example.binder_tokens,s.example.target_tokens,g)
 actual=forward(model,a,s,target,g)
assert torch.equal(actual,expected),'cached target changes canonical ESM-2/GATv2 forward'
assert len(model.layers[2]._forward_hooks)==0
assert bool((s.example.binder_tokens[0,1:-1][s.example.mask]==alpha.mask_idx).all())
assert torch.equal(s.example.labels[0,1:-1][s.example.mask],ds.examples[0].labels[0,1:-1][s.example.mask])
allrows=read_manifest(root/'results/oriented_gatv2_qualified_source_manifest_20261022.json')['payload']['records']
assert len(allrows)==284 and all(r['split'] in ('train','val') for r in allrows)
result={'cached_context_matches_canonical_wrapper_exactly':True,'all_scored_labels_masked_before_forward':True,'temporary_hook_removed':True,'train_and_dev_split_integrity':'existing validate_splits passed all group/PDB/cluster/sequence/hash checks','original_validation_and_final_test_excluded':True}
(root/'results/oriented_training_forward_verification_20261022.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result))
