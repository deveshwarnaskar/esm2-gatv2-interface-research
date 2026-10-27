"""FIT-only audit of V65/V66 graph connectivity; no TEST/VALIDATION files."""
import pathlib,torch,json,statistics,collections
SOURCE=pathlib.Path("/mnt/d/V65_Kaggle_Pilot_20261027/smoke_assets/fit_fouratom.pt")
if not SOURCE.is_file():raise FileNotFoundError("Explicit FIT-only cache unavailable")
fit=torch.load(SOURCE,map_location="cpu",weights_only=False)["examples"]
assert len(fit)==935
fraction=[]
nonneighbor=0
total=0
connected=0
contacts=0
edges=0
noedge=[]
for r in fit:
 n=int(r["binder_n"])
 nb=int(r["edge_index"].shape[1])
 deg=torch.bincount(r["edge_index"][1],minlength=n)
 mask=deg>0
 nn=int((~mask).sum())
 nonneighbor+=nn
 total+=n
 connected+=int(mask.sum())
 contacts+=int(r["contact_mask"].sum())
 edges+=nb
 fraction.append(nn/n)
 if not nb:noedge.append(r["id"])
def quantile(a,p):
 s=sorted(a)
 return s[min(len(s)-1,int((len(s)-1)*p))]
out={
 "source":"SAbDab2 0.3.0 V65 FIT ONLY",
 "n_fit_complexes":len(fit),
 "binder_residues_total":total,
 "binder_residues_without_12A_antigen_edges":nonneighbor,
 "binder_residues_with_12A_antigen_edges":connected,
 "fraction_without_edges":nonneighbor/total,
 "per_complex_zero_neighbor_fraction":{"min":min(fraction),"median":quantile(fraction,.5),
      "p95":quantile(fraction,.95),"max":max(fraction)},
 "contact_residues_CA_10A":contacts,
 "interchain_edges_CA_12A_total":edges,
 "complexes_without_any_edges":len(noedge),
 "test_data_used":False,"validation_data_used":False,
 "note":"Quantifies extent of graph-out bias confound on FIT only. Does not establish impact on accuracy."
}
print(json.dumps(out,indent=2))
outpath=pathlib.Path("/home/dev/v65-evidence-github-20261027/results/v66_20261027/fit_neighbor_coverage.json")
outpath.parent.mkdir(parents=True,exist_ok=True)
outpath.write_text(json.dumps(out,indent=2)+"\n")
