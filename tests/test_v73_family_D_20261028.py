import sys,torch
sys.path.insert(0,"/mnt/d/V65_Kaggle_Pilot_20261027")
import v73_family_D_train as d
import v73_frozen_family_D_evaluator as e
rows=torch.load("/mnt/d/V65_Kaggle_Pilot_20261027/smoke_assets/fit_fouratom.pt",map_location="cpu",weights_only=False)["examples"]
assert d.FOLDS==e.FOLDS and d.FOLDS.keys()=={"D"}
check=[r for r in rows if r["family"] in d.FOLDS["D"]]
train=[r for r in rows if r["family"] not in d.FOLDS["D"]]
assert len(check)==173 and len(train)==762
assert not ({r["family"] for r in train}&{r["family"] for r in check})
assert e.RECIPES==("base_logit_ensemble","disagreement_graph_25pct")
print("V73_FAMILY_D_PREFLIGHT_PASS",len(check),len(train),len({r["family"] for r in check}),e.RECIPES)
