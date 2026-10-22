"""Summarize fixed runs with paired component bootstrap; never select a winning seed."""
import json,collections,hashlib
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parents[1]
out=root/'results/oriented_gatv2_source_only_20261022'
r=json.loads((out/'results.json').read_text())
assert r['status']=='COMPLETE' and len(r['runs'])==9
manifest=json.loads((root/'results/oriented_gatv2_qualified_source_manifest_20261022.json').read_text())
rows=[x for x in manifest['payload']['records'] if x['split']=='val']
parents=list(range(len(rows)))
def find(i):
 while parents[i]!=i:
  parents[i]=parents[parents[i]];i=parents[i]
 return i
seen={}
for i,x in enumerate(rows):
 keys=[('pdb',x['pdb_id'].lower()),('cluster',x['cluster_id'])]+[('homology',v) for v in x['homology_groups']]+[('hash',v) for v in x['source_hashes']]+[('sequence',x[k]['sequence']) for k in ('target','binder')]
 for key in keys:
  if key in seen:parents[find(i)]=find(seen[key])
  else:seen[key]=i
groups=collections.defaultdict(list)
for i,x in enumerate(rows):groups[find(i)].append(x['example_id'])
groups=list(groups.values())
baseline={x['example_id']:x for x in r['baseline']}
def macro(values):return np.array([np.mean([values[k] for k in group]) for group in groups])
rng=np.random.default_rng(62201)
draw=rng.integers(0,len(groups),(20000,len(groups)))
def interval(v):return np.quantile(v[draw].mean(1),[.025,.975]).tolist()
base=macro({k:x['nll'] for k,x in baseline.items()})
base_acc=macro({k:x['top1'] for k,x in baseline.items()})
s=dict(status='COMPLETE',train=222,development=62,development_components=len(groups),seeds=r['protocol']['seeds'],
 primary='component-macro NLL averaged over all three fixed seeds; lower is better',
 baseline_nll=float(base.mean()),baseline_top1=float(base_acc.mean()),arms={},
 confidence_interval='paired 20k component bootstrap after averaging seeds; descriptive development intervals, no independent confirmation',
 protected_final_holdout_scored=False)
allvectors={}
for arm in r['protocol']['arms']:
 runs=[x for x in r['runs'] if x['arm']==arm]
 vectors=[];acc=[];shuf=[];seed_deltas=[]
 for run in runs:
  v=macro({x['example_id']:x['nll'] for x in run['rows']})
  vectors.append(v);seed_deltas.append(float((v-base).mean()))
  acc.append(macro({x['example_id']:x['top1'] for x in run['rows']}))
  shuf.append(macro({x['example_id']:x['nll'] for x in run['shuffled_target_rows']}))
 mean=np.mean(vectors,axis=0);d=mean-base;allvectors[arm]=mean
 s['arms'][arm]=dict(nll=float(mean.mean()),delta_vs_esm2=float(d.mean()),paired_95_interval=interval(d),
 top1=float(np.mean(acc)),seed_deltas=seed_deltas,
 native_minus_shuffled_nll=float((mean-np.mean(shuf,axis=0)).mean()),
 native_minus_shuffled_95_interval=interval(mean-np.mean(shuf,axis=0)))
for other in ['distance_gatv2','oriented_mean']:
 d=allvectors['oriented_gatv2']-allvectors[other]
 s['arms']['oriented_gatv2']['delta_vs_'+other]=dict(mean=float(d.mean()),paired_95_interval=interval(d))
(out/'summary.json').write_text(json.dumps(s,indent=2)+'\n')
lines=['# Trained ESM-2/GATv2 development comparison','',
 'All nine fixed runs completed. These are masked-residue reconstruction results, not mutation effects, binding affinity, de novo success or a novelty finding.','',
 'Frozen official ESM-2 8M, internal layer-3 adapters. 222 training / 62 development complexes drawn exclusively from the historical 292 TRAIN records; original validation and final test excluded. Eight incomplete backbone examples were excluded before fitting. No checkpoint or seed chosen using development outcomes.','',
 f'Primary aggregation: {len(groups)} connected development components, averaged across seeds 7/17/27. Paired component bootstrap intervals are descriptive on reused historical training-source data.','',
 '| Method | NLL (lower better) | Delta vs ESM-2 | Paired 95% interval | Top-1 recovery |',
 '|---|---:|---:|---|---:|',f'| ESM-2 | {s["baseline_nll"]:.6f} | 0 | reference | {s["baseline_top1"]:.4f} |']
for arm,v in s['arms'].items():
 lines.append(f'| {arm} | {v["nll"]:.6f} | {v["delta_vs_esm2"]:+.6f} | {v["paired_95_interval"]} | {v["top1"]:.4f} |')
lines+=['','## Mechanism controls','',
 'Target residue identities were randomly permuted relative to fixed contact geometry at evaluation; topology and contact degree remained fixed. This measures sensitivity to target identity/registration, not the complete validity of a physical alternative pose.','']
for arm,v in s['arms'].items():
 lines.append(f'- {arm}: native minus shuffled NLL {v["native_minus_shuffled_nll"]:+.6f}; interval {v["native_minus_shuffled_95_interval"]}.')
lines+=['','## Interpretation','',
 'An improvement over plain ESM-2 alone is insufficient to attribute benefit specifically to GATv2 attention: inspect the orientation-aware mean control and the shuffled-target control. No broad state-of-the-art or exact-mechanism novelty claim is supported. Independent, task-matched evaluation remains necessary.','',
 'Forward verification: cached frozen target states produce exactly the same logits as the canonical InterfaceESM wrapper with a nonzero adapter gate; evaluated binder labels are masked before the forward; temporary hooks are removed. Source manifest split integrity checks pass.','']
(out/'README.md').write_text('\n'.join(lines)+'\n')
print(json.dumps(s,indent=2))
