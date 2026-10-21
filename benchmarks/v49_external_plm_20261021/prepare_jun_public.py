from pathlib import Path
import csv,json,hashlib
from compare_v49_jun import public_loader, DATA_SHA, PARTNER_SHA, hash_file
repo=Path("/mnt/d/RA_SACT_ExternalBenchmark_20261021/source_v49")
input=Path("/mnt/d/RA_SACT_ExternalBenchmark_20261021/public_inputs/jun_data3.xlsx")
out=Path("/mnt/d/RA_SACT_ExternalBenchmark_20261021/comparison")
assert hash_file(input)==DATA_SHA
assert hash_file(repo/"audit_sources/v49/jun_partners.tsv")==PARTNER_SHA
seqs,wt,targets,keys,y,nall=public_loader(repo)(input,repo/"audit_sources/v49/jun_partners.tsv")
assert len(targets)==52 and len(keys)==294 and y.shape==(294,52)
assert all(wt[pos-1]==wild for pos,wild,mut in keys)
(out/"jun_bzip_wt.fasta").write_text(">JUN_bZIP_frozen_experimental_region_not_full_length\n"+wt+"\n")
with (out/"jun_mutation_keys.csv").open("w",newline="") as f:
 w=csv.writer(f);w.writerow(["position","wildtype","mutant"])
 w.writerows(keys)
report={"wt_seq_length":len(wt),"n_mutations":len(keys),"n_unique_positions":len(set(k[0] for k in keys)),"n_contexts":len(targets),"workbook_sha256":DATA_SHA,"partner_sha256":PARTNER_SHA,"sequence_sha256":hashlib.sha256(wt.encode()).hexdigest(),"assay_note":"This is the experimentally assayed JUN bZIP construct, not the canonical 331-residue JUN protein"}
(out/"jun_mutation_metadata.json").write_text(json.dumps(report,indent=2)+"\n")
print(json.dumps(report))
