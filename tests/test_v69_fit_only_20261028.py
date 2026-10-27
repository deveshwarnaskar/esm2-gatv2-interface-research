"""V69 FIT-only preflight against frozen seed-11 no-graph checkpoint."""
import pathlib,sys,time,torch
B=pathlib.Path("/mnt/d/V65_Kaggle_Pilot_20261027")
sys.path.insert(0,str(B))
import v69_train_fit_only as v69
torch.set_num_threads(2)
base=B/"smoke_assets"
fit=torch.load(base/"fit_fouratom.pt",weights_only=False,map_location="cpu")["examples"]
assert len(fit)==935
r=fit[0]
esm,alpha,e,d=v69.load_pretrained(base,torch.device("cpu"))
feat=v69.cache_cmlm([r],e,d,torch.device("cpu"),B/"v69_smoke_fit_only_features.pt",time.monotonic()+250)[0]
ck=torch.load(B/"kaggle_replicate_completed_output/v65_repl_no_graph_seed11.pt",weights_only=False,map_location="cpu")
assert ck["arm"]=="no_graph" and ck["seed"]==11 and ck["steps"]==3740
no=v69.GraphESM(esm,alpha,"no_graph").eval()
missing,extra=no.load_state_dict(ck["trainable"],strict=False)
assert not extra and all(k.startswith("backbone.") for k in missing)
no.requires_grad_(False)
with torch.no_grad():logits=no(r,feat,torch.device("cpu")).detach()
for arm in ("aligned","shuffled"):
 torch.manual_seed(11)
 model=v69.SignedGatedResidual()
 out,delta,g=model(r,feat,logits,arm,11)
 assert torch.equal(out,logits) and torch.count_nonzero(delta)==0
 assert float(g.min())>=-1.0 and float(g.max())<=1.0
 # Force a small nonzero class response to check negative/positive gates and cap.
 with torch.no_grad():model.delta_head.weight.copy_(torch.randn_like(model.delta_head.weight)*.02)
 out,delta,g=model(r,feat,logits,arm,11)
 assert torch.all(torch.abs(delta)<=0.500001)
 # Degree-free residues must have delta zero, due to graph mask and biasless head.
 neighbors=torch.zeros(r["binder_n"],dtype=torch.bool)
 neighbors[r["edge_index"][1]]=True
 assert (~neighbors).any() and torch.count_nonzero(delta[~neighbors])==0
 loss,nat,mask=v69.loss_for(out,r,torch.device("cpu"))
 (loss+.2*delta.square().mean()).backward()
 grads=dict(model.named_parameters())
 for name in ("graph.q.weight","graph.k.weight","graph.score.weight","graph.edge.weight","delta_head.weight","gate.0.weight","gate.2.weight"):
  g=grads[name].grad
  assert g is not None and torch.isfinite(g).all() and float(g.abs().sum())>1e-10,(arm,name)
 print("PASS_V69_ARM",arm,"INIT_EXACT","BOUNDED","SIGNED","ZERO_NON_NEIGHBOR",
       "GRADIENTS",len(grads),"FIT_CONTACT_RESIDUES",int(mask.sum()),flush=True)
# Training means real labels only in loss_for; CMLM cached only target-native features.
assert "binder_seq" not in v69.SignedGatedResidual.forward.__code__.co_names
print("ALL_V69_SMOKE_TESTS_PASS")
