"""Freeze a source-train-only family-component split before outcome evaluation."""
import gzip,json,hashlib
from pathlib import Path
from interface_esm.data.dataset import read_manifest,write_manifest,digest
root=Path('/mnt/d/ESM2_GATv2_Trained_Audit_20261022')
source=root/'results/diagnosis_cohort_20260929_446644d3018d/manifest.json.gz'
doc=json.load(gzip.open(source,'rt'))
assert digest(doc['payload'])==doc['sha256']
rows=[r for r in doc['payload']['records'] if r['split']=='train']
assert len(rows)==292
parents=list(range(len(rows)))
def find(i):
 while parents[i]!=i:
  parents[i]=parents[parents[i]];i=parents[i]
 return i
seen={}
for i,r in enumerate(rows):
 keys=[('homology',g) for g in r['homology_groups']]+[('pdb',r['pdb_id'].lower()),('cluster',r['cluster_id'])]+[('hash',h) for h in r['source_hashes']]+[('sequence',r[k]['sequence']) for k in ('target','binder')]
 for g in keys:
  if g in seen: parents[find(i)]=find(seen[g])
  else:seen[g]=i
components={}
for i,r in enumerate(rows):components.setdefault(find(i),[]).append(r)
groups=sorted(components.values(),key=lambda rs:hashlib.sha256(('oriented-audit-source-only-20261022:'+min(r['example_id'] for r in rs)).encode()).hexdigest())
n=0
for rs in groups:
 split='val' if n<64 else 'train'
 if split=='val':n+=len(rs)
 for r in rs:r['split']=split
out=root/'results/oriented_gatv2_source_only_manifest_20261022.json'
write_manifest(rows,out,metadata={'purpose':'source-train-only development split; original val/test excluded','source_sha256':doc['sha256'],'split_rule':'homology connected components sorted by fixed salted sha256; first components to >=64 examples become dev','protected_final_holdout_scored':False})
read_manifest(out)
print(json.dumps({'path':str(out),'train':sum(r['split']=='train' for r in rows),'dev':sum(r['split']=='val' for r in rows),'components':len(groups)}))
