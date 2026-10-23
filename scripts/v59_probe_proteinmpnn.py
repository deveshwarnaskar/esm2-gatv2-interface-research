"""Inspect licensed official ProteinMPNN CA-only checkpoint without altering it."""
import sys, torch
from pathlib import Path
OFFICIAL=Path("/mnt/d/RA_SACT_ExternalBenchmark_20261021/external_official/ProteinMPNN")
sys.path.insert(0,str(OFFICIAL))
from protein_mpnn_utils import ProteinMPNN, gather_nodes
state=torch.load(OFFICIAL/"ca_model_weights/v_48_020.pt",map_location="cpu",weights_only=False)
print("CHECKPOINT_KEYS",list(state))
print("NEIGHBORS",state.get("num_edges"))
print("MODEL_KEYS",list(state.get("model_state_dict",{}))[:10])
kwargs=dict(num_letters=21,node_features=128,edge_features=128,hidden_dim=128,
   num_encoder_layers=3,num_decoder_layers=3,k_neighbors=int(state.get("num_edges",48)),
   augment_eps=0.0,dropout=0.0,ca_only=True)
mpnn=ProteinMPNN(**kwargs)
print("LOAD",mpnn.load_state_dict(state["model_state_dict"],strict=True))
mpnn.eval()
ca=torch.cumsum(torch.randn(1,30,3)*0.3+torch.tensor([3.8,0.,0.]),1)
mask=torch.ones(1,30)
idx=torch.arange(30)[None,:]
chains=torch.ones(1,30)
with torch.no_grad():
    e,j=mpnn.features(ca,mask,idx,chains)
    h=mpnn.W_e(e)
    v=torch.zeros((1,30,h.shape[-1]))
    att=gather_nodes(mask.unsqueeze(-1),j).squeeze(-1)
    att=mask.unsqueeze(-1)*att
    for layer in mpnn.encoder_layers:v,h=layer(v,h,j,mask,att)
print("OUTPUT",v.shape,torch.isfinite(v).all().item(),v.std().item())
