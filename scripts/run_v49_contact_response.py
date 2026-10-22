"""Fixed exploratory measured-response experiment: ESM-2 + GATv2 + V49."""
import argparse,copy,hashlib,json,random,time
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import torch
from interface_esm.model import load_small_esm2
from interface_esm.graph import InterfaceGraph
from interface_esm.pose_registration_adapter import permute_edge_registration
from interface_esm.v49_contact_response import ContactResponseModel,PolicyEvidencePanel,policy_panel,crossfit_feature_reliability
from scripts.experiments.run_v19_reference_kernel_jun_confirmation import load_jun_panels,DATA_SHA,PARTNER_SHA,sha
from evaluate_matched_fos_internal import graph_from_pdb,calc_metrics
import v49_ra_sact_reference as v49

STRUCTURES={"FOS":("1fos.pdb","E","F"),"JUN":("1jun.pdb","A","B"),"ATF2":("1t2k.pdb","D","C")}
def save(path,value):
 tmp=path.with_suffix(".tmp");tmp.write_text(json.dumps(value,indent=2,allow_nan=False)+"\n");tmp.replace(path)
def meta(p):return dict(gate=p.gate,chosen=p.chosen,anchors=list(p.anchors),eval_indices=list(p.eval_indices))
def proxy(p):return SimpleNamespace(**p)
def fit(Y,seqs,seed):
 return v49.fit_source_policy(Y,seqs,gate_seed=seed,gate_permutations=5000)

def prepare(root,workbook,out,seqs,wt,names,keys,Y):
 path=out/"prepared_source_evidence.json"
 if path.exists():
  d=json.loads(path.read_text())
  assert d["workbook_sha256"]==DATA_SHA
  assert d["experiment_config_sha256"]==sha(root/"configs/v49_contact_response_20261022.json")
  return d
 pos={name:names.index(name) for name in STRUCTURES}
 bg=[j for j in range(len(names)) if j not in pos.values()]
 sourceY=Y[bg];scale=max(float(np.std(sourceY)),1e-5)
 # Fixed source-context hash folds, independent of any response magnitude.
 order=sorted(range(len(bg)),key=lambda k:hashlib.sha256(("contact-risk:"+names[bg[k]]).encode()).hexdigest())
 folds=[order[k::3] for k in range(3)]
 predicted=np.zeros_like(sourceY);visible=np.zeros_like(sourceY,dtype=bool);risk_folds=[]
 for f,held in enumerate(folds):
  src=[i for i in range(len(bg)) if i not in held]
  print(json.dumps({"phase":"fit_source_reliability","fold":f,"sources":len(src),"held":len(held)}),flush=True)
  policy=fit(sourceY[src],[seqs[names[bg[k]]] for k in src],701+f)
  for k in held:
   predicted[k]=v49.predict_unseen_target(policy,sourceY[src],seqs[names[bg[k]]],sourceY[k,list(policy.anchors)])
   visible[k,list(policy.eval_indices)]=True
  risk_folds.append(dict(held_contexts=[names[bg[k]] for k in held],policy=meta(policy)))
 reliability=crossfit_feature_reliability(predicted,sourceY,visible,scale)
 print(json.dumps({"phase":"fit_common_background_policy","sources":len(bg)}),flush=True)
 p=fit(sourceY,[seqs[names[j]] for j in bg],20261022)
 source_predictions={};source_cal={}
 for name,j in pos.items():
  source_cal[name]=Y[j,list(p.anchors)].tolist()
  source_predictions[name]=v49.predict_unseen_target(p,sourceY,seqs[name],source_cal[name]).tolist()
 contexts={}
 for name,j in pos.items():
  src=[i for i in range(len(names)) if i!=j]
  print(json.dumps({"phase":"fit_outer_policy","target":name,"sources":len(src)}),flush=True)
  ptest=fit(Y[src],[seqs[names[k]] for k in src],20261010+j%6)
  cal=Y[j,list(ptest.anchors)].tolist()
  pred=v49.predict_unseen_target(ptest,Y[src],seqs[name],cal)
  contexts[name]=dict(policy=meta(ptest),calibration=cal,prediction=pred.tolist())
 d=dict(workbook_sha256=DATA_SHA,partner_sha256=PARTNER_SHA,
  experiment_config_sha256=sha(root/"configs/v49_contact_response_20261022.json"),
  source_only_risk_contexts=[names[j] for j in bg],risk_folds=risk_folds,
  source_scale=scale,feature_reliability=reliability.tolist(),
  common_source_policy=meta(p),source_predictions=source_predictions,
  source_calibration=source_cal,contexts=contexts,
  note="Prepared evidence stores predictions and allowed calibration only; no outer evaluation outcomes.")
 save(path,d);return d

def run(args):
 root=args.repo.resolve();torch.set_num_threads(2)
 cfg=json.loads((root/"configs/v49_contact_response_20261022.json").read_text())
 out=root/"results/v49_contact_response_20261022";out.mkdir(parents=True,exist_ok=True)
 assert sha(args.workbook)==DATA_SHA
 assert sha(root/"audit_sources/v49/jun_partners.tsv")==PARTNER_SHA
 seqs,wt,names,keys,y,_=load_jun_panels(args.workbook,root/"audit_sources/v49/jun_partners.tsv")
 Y=y.T.astype(np.float64);assert Y.shape==(52,294)
 d=prepare(root,args.workbook,out,seqs,wt,names,keys,Y)
 model,alpha=load_small_esm2();model.requires_grad_(False).eval()
 convert=alpha.get_batch_converter();_,_,bt=convert([("reference",wt)])
 positions=torch.tensor([int(k[0])-1 for k in keys],dtype=torch.long)
 muts=torch.tensor([alpha.get_idx(k[2]) for k in keys])
 natives=torch.tensor([alpha.get_idx(k[1]) for k in keys])
 mutation_ids=[(int(p)-1,w,m) for p,w,m in keys]
 with torch.no_grad():basehidden=model(bt,repr_layers=[6])["representations"][6][0,1:-1]
 structures={}
 folder=root/"benchmarks/jun_fos_realpose_internal_20261022"
 for name,(file,tc,bc) in STRUCTURES.items():
  g,geometry=graph_from_pdb(folder/file,wt,seqs[name],keys,chain_target=tc,chain_binder=bc)
  _,_,tt=convert([(name,seqs[name])])
  with torch.no_grad():ts=model(tt,repr_layers=[3])["representations"][3][0,1:-1]
  structures[name]=dict(graph=g,geometry=geometry,target=ts)
 result=dict(status="RUNNING",config=cfg,workbook_sha256=DATA_SHA,
  interpretation="Exploratory reused JUN-family contexts with imperfect structural templates; not independent confirmation.",
  original_final_holdout_scored=False,contexts={})
 for hold in STRUCTURES:
  sources=[n for n in STRUCTURES if n!=hold]
  prepared={}
  for name in sources:
   pred=d["source_predictions"][name]
   panel=policy_panel(wt,mutation_ids,pred,d["feature_reliability"],
         proxy(d["common_source_policy"]),d["source_calibration"][name],d["source_scale"])
   prepared[name]=dict(panel=panel,v49=torch.tensor(pred,dtype=torch.float32),
                       truth=torch.tensor(Y[names.index(name)],dtype=torch.float32))
  target=d["contexts"][hold];ev=np.asarray(target["policy"]["eval_indices"],dtype=int)
  assert len(ev)==282 and not set(ev)&set(target["policy"]["anchors"])
  target_panel=policy_panel(wt,mutation_ids,target["prediction"],d["feature_reliability"],
         proxy(target["policy"]),target["calibration"],d["source_scale"])
  vtarget=torch.tensor(target["prediction"],dtype=torch.float32)
  context=dict(geometry=structures[hold]["geometry"],eval_indices=ev.tolist(),
    calibration_indices=target["policy"]["anchors"],baseline=None,runs=[])
  for arm in cfg["arms"]:
   for seed in cfg["seeds"]:
    torch.manual_seed(seed);np.random.seed(seed);random.seed(seed)
    net=ContactResponseModel(model,arm)
    params=[p for p in net.parameters() if p.requires_grad]
    optim=torch.optim.AdamW(params,lr=cfg["lr"],weight_decay=cfg["weight_decay"])
    history=[];start=time.time()
    for step in range(cfg["steps"]):
     net.train();optim.zero_grad(set_to_none=True);lossval=0.
     for name in sources:
      z=structures[name];e=prepared[name]
      pred=net(bt,z["target"],z["graph"],e["panel"],positions,muts,natives,basehidden,e["v49"])
      loss=((pred-e["truth"])/d["source_scale"]).square().mean()/len(sources)
      if not torch.isfinite(loss):raise ValueError("nonfinite training loss")
      loss.backward();lossval+=float(loss.detach())
     torch.nn.utils.clip_grad_norm_(params,1.,error_if_nonfinite=True);optim.step()
     history.append(lossval)
    net.eval();z=structures[hold]
    def predict(panel=target_panel,target_states=z["target"],graph=z["graph"]):
     with torch.no_grad():
      return net(bt,target_states,graph,panel,positions,muts,natives,basehidden,vtarget).numpy()
    scores=predict()
    # Compute all counterfactual predictions BEFORE consulting outer outcomes.
    gen=torch.Generator().manual_seed(82101)
    shuffled=predict(target_states=z["target"][torch.randperm(len(z["target"]),generator=gen)])
    wrong_geometry=predict(graph=permute_edge_registration(z["graph"]))
    zero=PolicyEvidencePanel(target_panel.scores,target_panel.available,torch.zeros_like(target_panel.reliability),target_panel.context)
    fallback=predict(panel=zero);assert np.array_equal(fallback,vtarget.numpy())
    # Evidence removal preserves reliability so it tests the internal evidence path.
    no_memory=PolicyEvidencePanel(torch.zeros_like(target_panel.scores),torch.zeros_like(target_panel.available),
                 target_panel.reliability,torch.zeros_like(target_panel.context))
    evidence_off=predict(panel=no_memory)
    # Only now use the outer evaluation outcomes to score immutable predictions.
    truth=Y[names.index(hold)]
    if context["baseline"] is None:context["baseline"]=calc_metrics(vtarget.numpy(),truth,ev)
    row=dict(arm=arm,seed=seed,source_contexts=sources,source_labels=588,
       target_calibration_labels=12,steps=cfg["steps"],seconds=time.time()-start,
       loss_start=history[0],loss_end=history[-1],history=history,
       metrics=calc_metrics(scores,truth,ev),
       evidence_off_metrics=calc_metrics(evidence_off,truth,ev),
       target_identity_shuffled_metrics=calc_metrics(shuffled,truth,ev),
       edge_geometry_shuffled_metrics=calc_metrics(wrong_geometry,truth,ev),
       mean_abs_internal_evidence_effect=float(np.mean(np.abs(scores[ev]-evidence_off[ev]))),
       mean_abs_target_identity_effect=float(np.mean(np.abs(scores[ev]-shuffled[ev]))),
       mean_abs_edge_geometry_effect=float(np.mean(np.abs(scores[ev]-wrong_geometry[ev]))),
       zero_reliability_exact_v49_fallback=True,
       prediction=scores.tolist(),
       gates=dict(graph=float(net.adapter.gate.detach()),evidence=float(net.adapter.evidence_residual_gate.detach()),late=float(net.late_gate.detach())))
    checkpoint=out/f"{hold}_{arm}_seed{seed}.pt"
    torch.save(dict(model={k:v for k,v in net.state_dict().items() if not k.startswith("backbone.")},
       config=cfg,source_contexts=sources,seed=seed,arm=arm),checkpoint)
    context["runs"].append(row);result["contexts"][hold]=context;save(out/"results.json",result)
    print(json.dumps(dict(phase="run_complete",target=hold,arm=arm,seed=seed,
        baseline=context["baseline"]["spearman"],spearman=row["metrics"]["spearman"],seconds=row["seconds"])),flush=True)
    del net,optim
 result["status"]="COMPLETE";save(out/"results.json",result)
 print("COMPLETE",flush=True)

if __name__=="__main__":
 p=argparse.ArgumentParser();p.add_argument("--repo",type=Path,required=True);p.add_argument("--workbook",type=Path,required=True)
 run(p.parse_args())
