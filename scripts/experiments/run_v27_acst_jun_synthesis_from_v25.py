#!/usr/bin/env python3
from __future__ import annotations
import argparse, json
from pathlib import Path
import numpy as np
SEED=20261010; BOOT=20000
EXP_SIMPLE=0.6152611201673314; EXP_CONS=0.6127009801504468

def boot(x):
    x=np.asarray(x,float); rg=np.random.default_rng(SEED); vals=np.empty(BOOT)
    for i in range(BOOT): vals[i]=x[rg.integers(0,len(x),size=len(x))].mean()
    lo,hi=np.quantile(vals,[0.025,0.975]); return {"mean":float(x.mean()),"ci95":[float(lo),float(hi)],"repeats":BOOT,"seed":SEED}

def main():
    ap=argparse.ArgumentParser(); ap.add_argument("--v25-result",required=True); ap.add_argument("--output",required=True); a=ap.parse_args()
    r=json.loads(Path(a.v25_result).read_text())
    sm=float(r["macro"]["SIMPLE_SELECTOR"]["spearman"]); cm=float(r["macro"]["CONSENSUS"]["spearman"])
    if abs(sm-EXP_SIMPLE)>1e-12 or abs(cm-EXP_CONS)>1e-12: raise RuntimeError("V25 reproduction mismatch")
    targets=list(r["per_target"]["SIMPLE_SELECTOR"].keys())
    s=np.array([r["per_target"]["SIMPLE_SELECTOR"][t]["spearman"] for t in targets],float)
    c=np.array([r["per_target"]["CONSENSUS"][t]["spearman"] for t in targets],float)
    wins=int(np.sum(s>c))
    out={"schema_version":1,"analysis":"V27 ACST JUN evidence synthesis from frozen V25 outer results","novelty_claim":"NONE","protected_holdout_opened":False,
         "macro":{"ACST":r["macro"]["SIMPLE_SELECTOR"],"CONSENSUS":r["macro"]["CONSENSUS"]},
         "bootstrap":{"ACST":boot(s),"ACST_minus_CONSENSUS":boot(s-c)},"targets_ACST_beats_CONSENSUS":wins,
         "selection":{k:v["chosen"] for k,v in r["simple_selection"].items()},
         "per_target":{t:{"ACST":float(s[i]),"CONSENSUS":float(c[i])} for i,t in enumerate(targets)},
         "reproduction":{"V25_simple":True,"V25_consensus":True}}
    p=Path(a.output); p.parent.mkdir(parents=True,exist_ok=True); p.write_text(json.dumps(out,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"macro":out["macro"],"bootstrap":out["bootstrap"],"wins":wins,"selection":out["selection"]},sort_keys=True))
if __name__=="__main__": main()
