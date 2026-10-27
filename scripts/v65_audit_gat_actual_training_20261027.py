import sys,torch,math
from pathlib import Path
b=Path("/mnt/d/V65_Kaggle_Pilot_20261027")
sys.path.insert(0,str(b))
from v65_train_replicates_fit_only import GraphESM,load_pretrained
torch.set_num_threads(2)
backbone,alphabet,e,d=load_pretrained(b/"smoke_assets",torch.device("cpu"))
for arm in ("gatv2","mean","no_graph"):
 torch.manual_seed(11)
 network=GraphESM(backbone,alphabet,arm)
 trained=torch.load(b/f"kaggle_replicate_completed_output/v65_repl_{arm}_seed11.pt",weights_only=False,map_location="cpu")
 print("ARM",arm,flush=True)
 for k in ["graph.q.weight","graph.k.weight","graph.v.weight","graph.edge.weight","graph.score.weight","graph.out.weight","graph.out.bias","graph_fc.weight","struct_fc.weight","head.3.weight"]:
  a=network.state_dict()[k].float()
  t=trained["trainable"][k].float()
  delta=float((a-t).norm())
  print(k,"DIFF_FROM_SEEDED_INIT",round(delta,6),flush=True)
 # Compare noncontact outputs (pretrained CMLM features), where the graph should ideally contribute zero:
 features=torch.load(b/"smoke_cmlm_temp.pt",weights_only=False,map_location="cpu")["cmlm"][0]
 example=torch.load(b/"smoke_assets/fit_fouratom.pt",weights_only=False,map_location="cpu")["examples"][0]
 network.load_state_dict(trained["trainable"],strict=False)
 net=network.graph
 m=torch.zeros(example["binder_n"],dtype=torch.bool)
 m[example["edge_index"][1]]=True
 with torch.no_grad():
  ctx=net(features["target_h"].float(),features["binder_h"].float(),example["edge_index"],example["target_coords"],example["binder_coords"])
  print("CONTACT_RES",int(m.sum()),"NONCONTACT_RES",int((~m).sum()),flush=True)
  if (~m).any():print("NONCONTACT_CTX_NORM",round(float(ctx[~m].norm(dim=1).mean()),5),flush=True)
