"""V70 preflight exclusively original FIT: family non-overlap and mixture correctness."""
from pathlib import Path
import sys,torch,collections,time
B=Path("/mnt/d/V65_Kaggle_Pilot_20261027")
sys.path.insert(0,str(B))
import v70_family_holdout as v
torch.set_num_threads(2)
rows=torch.load(B/"smoke_assets/fit_fouratom.pt",map_location="cpu",weights_only=False)["examples"]
assert len(rows)==935
assert sum(r["family"] in v.FOLDS["A"] for r in rows)==189
assert sum(r["family"] in v.FOLDS["B"] for r in rows)==178
assert not set(v.FOLDS["A"]) & set(v.FOLDS["B"])
for fold,groups in v.FOLDS.items():
 train=[r for r in rows if r["family"] not in groups]
 test=[r for r in rows if r["family"] in groups]
 assert not set(r["family"] for r in train) & set(r["family"] for r in test)
 print("FOLD_SPLIT_PASS",fold,"train",len(train),"heldout",len(test),"heldout_families",len(groups),flush=True)
esm,alphabet,enc,dec=v.load_pretrained(B/"smoke_assets",torch.device("cpu"))
r=rows[0]
feat=v.cache_cmlm([r],enc,dec,torch.device("cpu"),
 B/"v70_fit_only_preflight_features.pt",time.monotonic()+300)[0]
outputs={}
for arm in v.ARMS:
 torch.manual_seed(11)
 net=v.GraphESM(esm,alphabet,arm)
 logits=net(r,feat,torch.device("cpu"))
 loss,truth,mask=v.loss_for(logits,r,torch.device("cpu"))
 assert torch.isfinite(logits).all() and torch.isfinite(loss)
 loss.backward()
 outputs[arm]=logits.detach()
 print("ARM_SMOKE_PASS",arm,"loss",float(loss),"contact",int(mask.sum()),flush=True)
raw=outputs["gatv2"]-outputs["no_graph"]
for a in (-.5,0,.5,1):
 mix=outputs["no_graph"]+a*raw
 assert torch.isfinite(mix).all() and mix.shape==outputs["no_graph"].shape
uncertain=(outputs["no_graph"].softmax(-1).max(-1).values<.7)[:,None]
for a in (-.5,.5):
 mix=outputs["no_graph"]+a*uncertain*raw
 assert torch.equal(mix[~uncertain.squeeze(-1)],outputs["no_graph"][~uncertain.squeeze(-1)])
print("PREDECLARED_MIXTURES_AND_MASK_PASS")
