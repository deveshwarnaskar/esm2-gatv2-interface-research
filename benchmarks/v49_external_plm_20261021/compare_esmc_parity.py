import csv,json,hashlib
from pathlib import Path
from math import isfinite
root=Path("/mnt/d/RA_SACT_ExternalBenchmark_20261021/comparison")
old=root/"esmc-300m"
new=root/"esmc-300m-torch211"
def readcsv(p):
 with open(p,newline="") as f:
  return [(int(r["position"]),r["wildtype"],r["mutant"],float(r["score"])) for r in csv.DictReader(f)]
o=readcsv(old/"esmc-300m_zero_shot.csv")
n=readcsv(new/"esmc-300m_zero_shot.csv")
assert len(o)==len(n)==294
assert all(x[:3]==y[:3] for x,y in zip(o,n))
delta=[abs(x[3]-y[3]) for x,y in zip(o,n)]
assert all(isfinite(x) for x in delta)
a=json.loads((old/"esmc-300m_vs_v49.json").read_text())
b=json.loads((new/"esmc-300m_vs_v49.json").read_text())
a2=json.loads((old/"esmc-300m_assisted_vs_v49.json").read_text())
b2=json.loads((new/"esmc-300m_assisted_vs_v49.json").read_text())
out={"old_torch":"2.5.1+cpu","new_torch":"2.11.0+cpu",
"n_mutations":len(delta),"max_abs_raw_score_diff":max(delta),"mean_abs_raw_score_diff":sum(delta)/len(delta),
"old_zero_shot_spearman":a["model_macro_spearman"],"new_zero_shot_spearman":b["model_macro_spearman"],
"old_assisted_spearman":a2["macro_spearman"],"new_assisted_spearman":b2["macro_spearman"],
"zero_shot_metric_abs_diff":abs(a["model_macro_spearman"]-b["model_macro_spearman"]),
"assisted_metric_abs_diff":abs(a2["macro_spearman"]-b2["macro_spearman"]),
"checkpoint_revision":b["revision"],"status":"PARITY_COMPARISON_COMPLETE"}
(root/"esmc-300m-torch211"/"parity_result.json").write_text(json.dumps(out,indent=2)+"\n")
print(json.dumps(out,indent=2))
