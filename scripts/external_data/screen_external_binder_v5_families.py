#!/usr/bin/env python3
from __future__ import annotations
import gzip, hashlib, json
from collections import defaultdict, Counter
from pathlib import Path
from Bio.Align import PairwiseAligner, substitution_matrices

ROOT=Path('/home/dev/esm2-gatv2-interface-research')
INV=ROOT/'results/external_binder_source_v5_inventory_20261006/source_inventory.json'
V4=ROOT/'results/external_binder_family_screen_v4_20261006/manifest.json'
HISTORY=ROOT/'results/post_release_initial_20260930/historical_exclusion_catalog.json.gz'
POST64=[ROOT/f'results/post_release_independent_20261001/manifest.json.gz.part0{i}' for i in range(3)]
FUTURE=ROOT/'results/post_release_future_20261001/manifest.json.gz'
DOCK=ROOT/'results/dockground_successor_family_screen_20261005/family_components.json'
OUT=ROOT/'results/external_binder_family_screen_v5_20261006'
INV_SHA='6f44f7e8505eec639e0dddbadf370b4eae40d3ef4503d670c16934adf7b5dadb'
V4_SHA='3f35431db0da87a044ad3710c1f0f75b08e0ac4cd09533c12fd0bca72c5b7da2'
AA20=set('ACDEFGHIKLMNPQRSTVWY')

def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(1<<20),b''):h.update(b)
 return h.hexdigest()
def loadgz(p):
 with gzip.open(p,'rt') as f:return json.load(f)
def loadparts(ps):return json.loads(gzip.decompress(b''.join(p.read_bytes() for p in ps)).decode())
def req(s,label):
 s=(s or '').strip().upper()
 if not s or not set(s)<=AA20:raise ValueError(f'noncanonical {label}')
 return s
def hom(a,b,aln):
 if a==b:
  n=len(a);return {'identity':1.0,'aligned':n,'shorter_coverage':1.0,'longer_coverage':1.0,'whole_chain':True,'embedded_domain':n>=40}
 if min(len(a),len(b))/max(len(a),len(b))<0.40:return None
 x=next(iter(aln.align(a,b)),None)
 if x is None:return None
 n=m=0
 for (a0,a1),(b0,b1) in zip(*x.aligned):
  n+=int(a1-a0);m+=sum(u==v for u,v in zip(a[a0:a1],b[b0:b1]))
 if not n:return None
 ident=m/n;sc=n/min(len(a),len(b));lc=n/max(len(a),len(b));whole=ident>=.30 and n/len(a)>=.80 and n/len(b)>=.80;dom=ident>=.40 and n>=40 and sc>=.80 and lc>=.40
 if not (whole or dom):return None
 return {'identity':float(ident),'aligned':int(n),'shorter_coverage':float(sc),'longer_coverage':float(lc),'whole_chain':bool(whole),'embedded_domain':bool(dom)}
class DSU:
 def __init__(self,n):self.p=list(range(n))
 def find(self,i):
  while self.p[i]!=i:self.p[i]=self.p[self.p[i]];i=self.p[i]
  return i
 def union(self,a,b):
  a,b=self.find(a),self.find(b)
  if a!=b:self.p[b]=a

def main():
 if sha(INV)!=INV_SHA:raise ValueError('V5 inventory changed')
 if sha(V4)!=V4_SHA:raise ValueError('V4 family manifest changed')
 inv=json.load(open(INV));v4=json.load(open(V4));hist=loadgz(HISTORY);post=loadparts(POST64);future=loadgz(FUTURE);dock=json.load(open(DOCK))
 anchors=defaultdict(set);apdb=set();acount=Counter()
 def add(label,pdb,seqs):
  acount[label]+=1
  if pdb:apdb.add(str(pdb).lower())
  for s in seqs:anchors[req(s,f'{label}:{pdb}')].add(f'{label}:{pdb}')
 for r in hist['records']:add('historical_'+str(r.get('official_row',{}).get('split','unknown')),r.get('pdb_id'),r['sequences'])
 for r in post['payload']['records']:add('post64',r['pdb_id'],[r['target']['sequence'],r['binder']['sequence']])
 for r in future['payload']['records']:add('future18',r['pdb_id'],[r['target']['sequence'],r['binder']['sequence']])
 for comp in dock['clean_components']:
  for m in comp['members']:
   for p in m.get('direct_pdb_ids',[]):apdb.add(p.lower())
   add('dockground26',m['pdb_id'],[m['target_sequence'],m['binder_sequence']])
 aitems=sorted((s,sorted(labs)) for s,labs in anchors.items())
 locked=[]
 for comp in v4['clean_components']:
  for m in comp['members']:
   locked.append({'source':'V4_locked_clean','pdb_id':m['pdb_id'],'binder_chain':m['binder_chain'],'target_chains':m['target_chains'],'chains':m['chains'],'locked':True})
 if sorted(x['pdb_id'] for x in locked)!=['7n3t','9hac','9had','9s83']:raise ValueError('unexpected V4 locked set')
 candidates=[]
 for r in inv['records']:
  chains=[{'role':'binder','chain':r['selected_binder_chain'],'sequence':req(r['binder_entity']['sequence'],r['pdb_id']+':binder')}]
  for e in r['target_entities']:
   chains.append({'role':'target','chain':'entity_'+e['entity_id'],'sequence':req(e['sequence'],r['pdb_id']+':target:'+e['entity_id'])})
  candidates.append({'source':'V5_RCSB','pdb_id':r['pdb_id'],'binder_chain':r['selected_binder_chain'],'target_chains':[x['chain'] for x in chains if x['role']=='target'],'chains':chains,'locked':False})
 aln=PairwiseAligner(mode='local',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-10,extend_gap_score=-0.5)
 checks=alignments=0;screened=[]
 for c in candidates:
  direct=[c['pdb_id']] if c['pdb_id'] in apdb else []
  hits=[]
  if not direct:
   for ch in c['chains']:
    for aseq,labs in aitems:
     checks+=1
     if min(len(ch['sequence']),len(aseq))/max(len(ch['sequence']),len(aseq))<.40:continue
     alignments+=1;st=hom(ch['sequence'],aseq,aln)
     if st:hits.append({'role':ch['role'],'chain':ch['chain'],'anchor_labels':labs,'anchor_sequence_sha256':hashlib.sha256(aseq.encode()).hexdigest(),**st})
  tainted=bool(direct or hits);screened.append({**c,'direct_anchor_pdb_hits':direct,'anchor_hits':hits,'anchor_tainted':tainted,'status':'ANCHOR_TAINTED' if tainted else 'ANCHOR_CLEAN'})
 clean_new=[r for r in screened if not r['anchor_tainted']]
 pool=locked+clean_new
 seqs=sorted({ch['sequence'] for r in pool for ch in r['chains']});sdsu=DSU(len(seqs));si={s:i for i,s in enumerate(seqs)};pairchecks=0
 for i,a in enumerate(seqs):
  for j in range(i):
   pairchecks+=1
   if hom(a,seqs[j],aln):sdsu.union(i,j)
 sc={s:sdsu.find(i) for s,i in si.items()};cdsu=DSU(len(pool));seen={}
 for i,r in enumerate(pool):
  keys=[('pdb',r['pdb_id'])]+[('seq',sc[ch['sequence']]) for ch in r['chains']]
  for k in keys:
   if k in seen:cdsu.union(i,seen[k])
   else:seen[k]=i
 groups=defaultdict(list)
 for i,r in enumerate(pool):groups[cdsu.find(i)].append(r)
 comps=[]
 for ms in groups.values():
  ids=sorted(x['pdb_id'] for x in ms);comps.append({'family_id':hashlib.sha256(json.dumps(ids,separators=(',',':')).encode()).hexdigest()[:20],'members':ms})
 comps.sort(key=lambda x:x['family_id'])
 summary={'schema_version':1,'status':'V5_FAMILY_GATE_PASS' if len(comps)>=5 else 'V5_FAMILY_GATE_FAIL_LT5_CLEAN_COMPONENTS','score_blind':True,'model_outputs_read':False,'novelty_claim':'NONE','inventory_sha256':INV_SHA,'v4_manifest_sha256':V4_SHA,'counts':{'locked_v4_records':len(locked),'new_v5_source_candidates':len(candidates),'new_v5_anchor_tainted':sum(x['anchor_tainted'] for x in screened),'new_v5_anchor_clean':len(clean_new),'clean_union_records':len(pool),'clean_union_family_components':len(comps),'anchor_sequence_count':len(anchors),'anchor_pdb_id_count':len(apdb),'anchor_pair_checks':checks,'anchor_alignments_run':alignments,'clean_union_pairwise_checks':pairchecks},'minimum_clean_components':5,'anchor_record_counts':dict(acount),'homology_rule':{'matrix':'BLOSUM62','gap_open':-10.0,'gap_extension':-0.5,'whole_chain_identity':0.30,'whole_chain_coverage_both':0.80,'embedded_domain_identity':0.40,'embedded_domain_min_aligned':40,'embedded_domain_shorter_coverage':0.80,'embedded_domain_longer_coverage':0.40,'length_ratio_prefilter':0.40},'guardrails':['All target entity canonical sequences and binder sequence are screened separately.','Historical validation/final are exclusion anchors only.','Four V4-clean records are carried forward unchanged.','Transitive family components link through either partner sequence.','No thresholds change after results.']}
 OUT.mkdir(parents=True,exist_ok=True);(OUT/'manifest.json').write_text(json.dumps({'summary':summary,'new_v5_records':screened,'clean_union_components':comps},indent=2,sort_keys=True));print(json.dumps(summary,sort_keys=True));
 for r in screened:print(r['pdb_id'],r['status'],len(r['anchor_hits']),r['direct_anchor_pdb_hits'])
 print('components',[(c['family_id'],[m['pdb_id'] for m in c['members']]) for c in comps])
if __name__=='__main__':main()
