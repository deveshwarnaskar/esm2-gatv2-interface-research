"""V66 preregistered unit tests and FIT-only model smoke; no TEST/VALIDATION."""
import sys, pathlib,torch,random,time
B=pathlib.Path("/mnt/d/V65_Kaggle_Pilot_20261027")
sys.path.insert(0,str(B))
import v66_train_fit_only as v66
import v65_train_replicates_fit_only as v65

def graph_unit(arm):
 torch.manual_seed(714)
 model=v66.CrossGraph(arm)
 with torch.no_grad():
  model.out.bias.fill_(0.4)
  model.norm.bias.fill_(0.3)
 tar=torch.randn(4,128)
 binder=torch.randn(3,128)
 xyz_t=torch.randn(4,4,3)
 xyz_b=torch.randn(3,4,3)
 edges=torch.tensor([[0,1,2],[0,0,2]],dtype=torch.long)
 output=model(tar,binder,edges,xyz_t,xyz_b)
 assert output.shape==(3,128)
 assert torch.equal(output[1],torch.zeros(128)),("no-neighbor output not exact zero",arm)
 assert output[[0,2]].abs().max()>0
 loss=(output[0]*torch.arange(128,dtype=torch.float32)).sum()+output[2].square().sum()/100
 loss.backward()
 for name in ("v.weight","out.weight"):
  grad=dict(model.named_parameters())[name].grad
  assert grad is not None and float(grad.abs().sum())>0,(arm,name)
 if arm=="gatv2":
  for name in ("q.weight","k.weight","score.weight","edge.weight"):
   g=dict(model.named_parameters())[name].grad
   assert g is not None and float(g.abs().sum())>1e-9,(arm,name,g)
 else:
  assert model.q.weight.grad is None
  assert model.score.weight.grad is None
 # Empty all-edge graph and zero binder count should not trigger bias artifacts
 empty=torch.empty((2,0),dtype=torch.long)
 no=model(tar,binder,empty,xyz_t,xyz_b)
 assert torch.equal(no,torch.zeros_like(binder))
 print("PASS synthetic",arm,"noncontact_exact_zero",float(output[1].abs().max()),
       "attention_grad_present" if arm=="gatv2" else "mean_value_grad_present",flush=True)

def real_fit_old_vs_repaired():
 # The original V65 trained source is a FIT-only archive loaded explicitly.
 torch.set_num_threads(2)
 root=B/"smoke_assets"
 backbone,alpha,enc,dec=v66.load_pretrained(root,torch.device("cpu"))
 sample=torch.load(root/"fit_fouratom.pt",weights_only=False,map_location="cpu")["examples"][0]
 n=sample["binder_n"]
 seen=torch.zeros(n,dtype=torch.bool)
 seen[sample["edge_index"][1]]=True
 assert 0<seen.sum()<n
 for arm in ("gatv2","mean"):
  old=v65.GraphESM(backbone,alpha,arm)
  new=v66.GraphESM(backbone,alpha,arm)
  ck=torch.load(B/f"kaggle_replicate_completed_output/v65_repl_{arm}_seed11.pt",
                weights_only=False,map_location="cpu")
  missing1,extra1=old.load_state_dict(ck["trainable"],strict=False)
  missing2,extra2=new.load_state_dict(ck["trainable"],strict=False)
  assert not extra1 and not extra2
  assert all(k.startswith("backbone.") for k in missing1+missing2)
  with torch.inference_mode():
   target=torch.randn(sample["target_n"],128)
   binder=torch.randn(n,128)
   args=(target,binder,sample["edge_index"],sample["target_coords"],sample["binder_coords"])
   original=old.graph(*args)
   corrected=new.graph(*args)
  assert (original[~seen].abs().sum()>0).item()
  assert torch.equal(corrected[~seen],torch.zeros_like(corrected[~seen]))
  assert torch.allclose(original[seen],corrected[seen],atol=0,rtol=0)
  print("PASS REAL FIT",arm,"contact_neighbor_residues",int(seen.sum()),
        "nonneighbor",int((~seen).sum()),"old_norm",float(original[~seen].norm(dim=-1).mean()),
        "new_norm",float(corrected[~seen].norm(dim=-1).mean()),flush=True)
 # Fit-only full model sanity: targets native FIT data only.
 features=v66.cache_cmlm([sample],enc,dec,torch.device("cpu"),
            B/"v66_smoke_fit_features.pt",time.monotonic()+500)
 for arm in ("gatv2","mean"):
  torch.manual_seed(11)
  model=v66.GraphESM(backbone,alpha,arm)
  probs=model(sample,features[0],torch.device("cpu"))
  loss,_,contact=v66.loss_for(probs,sample,torch.device("cpu"))
  assert torch.isfinite(loss)
  loss.backward()
  print("PASS FULL FIT",arm,probs.shape,"loss",float(loss),"contacts",int(contact.sum()),flush=True)

if __name__=="__main__":
 graph_unit("gatv2")
 graph_unit("mean")
 real_fit_old_vs_repaired()
 print("ALL_V66_PRE_FLIGHT_PASSED",flush=True)
