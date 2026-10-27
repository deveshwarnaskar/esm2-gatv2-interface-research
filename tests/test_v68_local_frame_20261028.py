"""V68 FIT-only graph SO(3), dynamic gradient and geometry sanity tests."""
from pathlib import Path
import sys,torch,time,math
B=Path("/mnt/d/V65_Kaggle_Pilot_20261027")
sys.path.insert(0,str(B))
import v68_train_fit_only as v68
import v66_train_fit_only as v66
torch.set_num_threads(2)
def rot(i):
 g=torch.Generator().manual_seed(20261028+i)
 q,r=torch.linalg.qr(torch.randn((3,3),generator=g))
 sign=torch.sign(torch.diag(r))
 sign[sign==0]=1
 q=q@torch.diag(sign)
 if torch.det(q)<0:q[:,-1]*=-1
 return q
def geometry_gate(rows):
 minima=[1e6,1e6]
 for row in rows:
  x=row["binder_coords"]
  ex=x[:,2,:]-x[:,1,:]
  ey=x[:,0,:]-x[:,1,:]
  assert torch.isfinite(x).all()
  lens=ex.norm(dim=-1)
  ortho=ey-(ey*ex).sum(-1,keepdim=True)/lens.square().clamp_min(1e-10)[:,None]*ex
  minima[0]=min(minima[0],float(lens.min()))
  minima[1]=min(minima[1],float(ortho.norm(dim=-1).min()))
 assert minima[0]>1e-4 and minima[1]>1e-4,("DEGENERATE_LOCAL_FRAME",minima)
 print("FIT_FRAME_GEOMETRY_GATE",len(rows),"min_CA_C",minima[0],"min_orthogonal_CA_N",minima[1],flush=True)

def functional_gate(row):
 for arm in ("gatv2","mean"):
  torch.manual_seed(11)
  original=v66.CrossGraph(arm)
  repaired=v68.CrossGraph(arm)
  repaired.load_state_dict(original.state_dict(),strict=True)
  target=torch.randn(row["target_n"],128)
  binder=torch.randn(row["binder_n"],128)
  inp=[target,binder,row["edge_index"],row["target_coords"],row["binder_coords"]]
  with torch.no_grad():
   base=repaired(*inp)
   controls=original(*inp)
   seen=torch.zeros(row["binder_n"],dtype=torch.bool)
   seen[row["edge_index"][1]]=True
   assert seen.any() and (~seen).any()
   assert torch.equal(base[~seen],torch.zeros_like(base[~seen]))
   assert torch.equal(controls[~seen],torch.zeros_like(controls[~seen]))
   if arm=="gatv2":
    assert float((base[seen]-controls[seen]).abs().mean())>1e-6,"Geometry change inert"
   else:
    assert torch.equal(base,controls),"Mean arm unexpectedly changed"
   for i in range(12):
    R=rot(i)
    tr=row["target_coords"]@R.T
    br=row["binder_coords"]@R.T
    candidate=repaired(target,binder,row["edge_index"],tr,br)
    maxdelta=float((candidate-base).abs().max())
    print("SO3",arm,i,"max_abs",maxdelta,flush=True)
    assert maxdelta<1e-4, (arm,i,maxdelta)
    if arm=="gatv2" and i==0:
     assert float((original(target,binder,row["edge_index"],tr,br)-controls).abs().mean())>1e-6
   empty=torch.empty((2,0),dtype=torch.long)
   zeros=repaired(target,binder,empty,row["target_coords"],row["binder_coords"])
   assert torch.equal(zeros,torch.zeros_like(binder))
  print("PASS LOCAL SO3",arm,flush=True)

def gradient_gate(row):
 net=v68.CrossGraph("gatv2")
 target=torch.randn(row["target_n"],128)
 binder=torch.randn(row["binder_n"],128)
 context=net(target,binder,row["edge_index"],row["target_coords"],row["binder_coords"])
 w=torch.randn_like(context)
 (context*w).sum().backward()
 for k in ("q.weight","k.weight","v.weight","edge.weight","score.weight","out.weight"):
  g=dict(net.named_parameters())[k].grad
  assert g is not None and torch.isfinite(g).all() and float(g.abs().sum())>1e-7,k
 print("PASS GRADIENT_DYNAMIC_ATTENTION",flush=True)

def full_model_fit_gate(row):
 root=B/"smoke_assets"
 esm,alphabet,e,d=v68.load_pretrained(root,torch.device("cpu"))
 cached=v68.cache_cmlm([row],e,d,torch.device("cpu"),B/"v68_fit_smoke_cmlm.pt",time.monotonic()+300)
 for arm in ("gatv2","mean"):
  net=v68.GraphESM(esm,alphabet,arm)
  logits=net(row,cached[0],torch.device("cpu"))
  loss,truth,contact=v68.loss_for(logits,row,torch.device("cpu"))
  assert logits.shape==(row["binder_n"],20) and torch.isfinite(loss)
  loss.backward()
  print("PASS FULL-FIT",arm,"loss",round(float(loss),6),"interface",int(contact.sum()),flush=True)

if __name__=="__main__":
 rows=torch.load(B/"smoke_assets/fit_fouratom.pt",weights_only=False,map_location="cpu")["examples"]
 assert len(rows)==935
 geometry_gate(rows)
 functional_gate(rows[0])
 gradient_gate(rows[0])
 full_model_fit_gate(rows[0])
 print("ALL_V68_PREFLIGHT_TESTS_PASSED",flush=True)
