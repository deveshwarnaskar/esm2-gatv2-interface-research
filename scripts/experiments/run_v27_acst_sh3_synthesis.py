#!/usr/bin/env python3
from __future__ import annotations
import argparse, importlib.util, json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
P = HERE / "run_v26_sh3_matched_onepanel_baselines.py"
spec = importlib.util.spec_from_file_location("v26", P)
v26 = importlib.util.module_from_spec(spec); assert spec.loader is not None; spec.loader.exec_module(v26)
m, v = v26.m, v26.v
EXP_SIMPLE = 0.7661099865047234
EXP_CONS = 0.7576501349527665


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--dms-dir", required=True); ap.add_argument("--output", required=True); args = ap.parse_args()
    wt, y, _ = m.load_native_myo3_panels(args.dms_dir)
    yflat, site_to_flat = v26.flatten_y(y, wt)
    S = np.full((8,58), np.nan); C = np.full((8,58), np.nan)
    top1s=[]; top3s=[]; top1c=[]; top3c=[]; sel={}
    for fold in range(4):
        test_names=m.FOLDS[fold]; test_idx=np.array([m.TARGETS.index(t) for t in test_names], int)
        train_idx=np.array([i for i in range(8) if i not in set(test_idx)], int)
        choice, ranking = v26.choose_simple(train_idx, yflat, site_to_flat)
        ctx=v26.build_simple_context(yflat, train_idx, site_to_flat)
        sel[str(fold)]={"chosen":{"kind":choice[0],"parameter":choice[1]},"anchors_1based":[int(p+1) for p in ctx["anchors"]],"inner_ranking":ranking}
        for t in test_idx:
            ps=v26.predict_simple(choice, yflat, yflat[t], ctx); pc=np.asarray(ctx["mu"],float)
            for p in ctx["eval_sites"]:
                flat=site_to_flat[p]; obs=yflat[t,flat]
                ms=m.panel_metrics(obs, v.zscore(ps[flat])); mc=m.panel_metrics(obs, v.zscore(pc[flat]))
                S[t,p]=ms["spearman"]; C[t,p]=mc["spearman"]
                top1s.append(ms["top1"]); top3s.append(ms["top3"]); top1c.append(mc["top1"]); top3c.append(mc["top3"])
    simple=float(np.nanmean(S)); cons=float(np.nanmean(C))
    if abs(simple-EXP_SIMPLE)>1e-12 or abs(cons-EXP_CONS)>1e-12: raise RuntimeError(f"V26 reproduction mismatch {simple} {cons}")
    delta=v.bootstrap_nan(S-C); bs=v.bootstrap_nan(S)
    per={m.TARGETS[t]:{"ACST":float(np.nanmean(S[t])),"CONSENSUS":float(np.nanmean(C[t]))} for t in range(8)}
    wins=sum(x["ACST"]>x["CONSENSUS"] for x in per.values())
    out={"schema_version":1,"analysis":"V27 ACST SH3 evidence synthesis","novelty_claim":"NONE","protected_holdout_opened":False,
         "macro":{"ACST":{"spearman":simple,"top1":float(np.mean(top1s)),"top3":float(np.mean(top3s))},"CONSENSUS":{"spearman":cons,"top1":float(np.mean(top1c)),"top3":float(np.mean(top3c))}},
         "bootstrap":{"ACST":bs,"ACST_minus_CONSENSUS":delta},"targets_ACST_beats_CONSENSUS":int(wins),"per_target":per,"selection":sel,
         "reproduction":{"V26_simple":True,"V26_consensus":True}}
    p=Path(args.output); p.parent.mkdir(parents=True,exist_ok=True); p.write_text(json.dumps(out,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"macro":out["macro"],"bootstrap":out["bootstrap"],"wins":wins,"selection":{k:x["chosen"] for k,x in sel.items()}},sort_keys=True))
if __name__=="__main__": main()
