"""Post-evaluation leakage audit: FIT and VALIDATION metadata only.
Never references the publisher TEST partition or vault.
"""
import csv,pathlib,json,collections,hashlib
ROOT=pathlib.Path("/mnt/d/V65_SAbDab2_20261027")
FIT=ROOT/"fit_data_private/fit_metadata.csv"
VAL=ROOT/"_isolated_validation_not_train/validation_metadata.csv"
a=list(csv.DictReader(FIT.open(encoding="utf-8",newline="")))
b=list(csv.DictReader(VAL.open(encoding="utf-8",newline="")))
assert len(a)==935 and len(b)==128
def vals(rows,k):
 return {r[k] for r in rows if r[k]}
fields=["INSTANCE","cif_file","PDB_ID","SABDAB_ID","Hseq","agresolvedseqs","ab_ag_cluster","ab_cluster","ab_ag_split"]
stats={k:len(vals(a,k)&vals(b,k)) for k in fields}
ag=lambda rows: {t for r in rows for t in r["agclusters"].split("/") if t}
stats["antigen_cluster_token_shared"]=len(ag(a)&ag(b))
CDR=lambda rows: {r["CDRH3"] for r in rows if r["CDRH3"]}
stats["exact_CDRH3_shared"]=len(CDR(a)&CDR(b))
groups_fit=collections.Counter(r["ab_ag_cluster"] for r in a)
groups_val=collections.Counter(r["ab_ag_cluster"] for r in b)
print(json.dumps({
 "train":len(a),"validation":len(b),"overlaps":stats,
 "fit_family_clusters":len(groups_fit),"val_family_clusters":len(groups_val),
 "validation_largest_family_count":groups_val.most_common(4),
 "same_publisher_train_partition":vals(a,"ab_ag_split")==vals(b,"ab_ag_split")=={"train"},
 "test_contents_opened":False},indent=2))
bad=["INSTANCE","cif_file","PDB_ID","SABDAB_ID","Hseq","agresolvedseqs",
     "ab_ag_cluster","ab_cluster","antigen_cluster_token_shared"]
if any(stats[k] for k in bad):
 raise SystemExit("LEAKAGE_ALERT cross-partition match found")

