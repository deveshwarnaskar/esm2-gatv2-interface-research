#!/usr/bin/env python3
from __future__ import annotations
import gzip, hashlib, json
from collections import defaultdict, Counter
from pathlib import Path
from Bio.Align import PairwiseAligner, substitution_matrices

ROOT=Path('/home/dev/esm2-gatv2-interface-research')
INVENTORY=ROOT/'results/external_binder_source_v3_20261006/source_inventory.json'
HISTORY=ROOT/'results/post_release_initial_20260930/historical_exclusion_catalog.json.gz'
POST64_PARTS=[ROOT/f'results/post_release_independent_20261001/manifest.json.gz.part0{i}' for i in range(3)]
FUTURE18=ROOT/'results/post_release_future_20261001/manifest.json.gz'
DOCKGROUND=ROOT/'results/dockground_successor_family_screen_20261005/family_components.json'
OUT=ROOT/'results/external_binder_family_screen_v3_20261006'
INVENTORY_SHA='550102f300a941eaf0778cae289c9887dc13cbb16675d3ef463d0cea1513237c'
AA20=set('ACDEFGHIKLMNPQRSTVWY')

def sha_file(p):
 h=hashlib.sha256();
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(1<<20),b''):h.update(b)
 return h.hexdigest()
def load_gz(p):
 with gzip.open(p,'rt') as f:return json.load(f)
def load_parts(parts):
 return json.loads(gzip.decompress(b''.join(p.read_bytes() for p in parts)).decode())
def req(s,label):
 s=(s or '').strip().upper()
 if not s or not set(s)<=AA20:raise ValueError(f'noncanonical sequence {label}')
 return s
def homology(a,b,aligner):
 if a==b:
  n=len(a);return dict(identity=1.0,aligned=n,shorter_coverage=1.0,longer_coverage=1.0,whole_chain=True,embedded_domain=bool(n>=40))
 if min(len(a),len(b))/max(len(a),len(b))<0.40:return None
 al=next(iter(aligner.align(a,b)),None)
 if al is None:return None
 aligned=matches=0
 for (a0,a1),(b0,b1) in zip(*al.aligned):
  aligned+=int(a1-a0);matches+=sum(x==y for x,y in zip(a[a0:a1],b[b0:b1]))
 if not aligned:return None
 ident=matches/aligned;sc=aligned/min(len(a),len(b));lc=aligned/max(len(a),len(b))
 whole=ident>=0.30 and aligned/len(a)>=0.80 and aligned/len(b)>=0.80
 dom=ident>=0.40 and aligned>=40 and sc>=0.80 and lc>=0.40
 if not (whole or dom):return None
 return dict(identity=float(ident),aligned=int(aligned),shorter_coverage=float(sc),longer_coverage=float(lc),whole_chain=bool(whole),embedded_domain=bool(dom))
class DSU:
 def __init__(self,n):self.p=list(range(n))
 def find(self,i):
  while self.p[i]!=i:self.p[i]=self.p[self.p[i]];i=self.p[i]
  return i
 def union(self,a,b):
  a,b=self.find(a),self.find(b)
  if a!=b:self.p[b]=a

def main():
 if sha_file(INVENTORY)!=INVENTORY_SHA:raise ValueError('V3 source inventory changed')
 inv=json.load(open(INVENTORY));hist=load_gz(HISTORY);post=load_parts(POST64_PARTS);future=load_gz(FUTURE18);dock=json.load(open(DOCKGROUND))
 if hist.get('sha256')!='507fbbb13640b3a474cf18384f0fb77aed99429130bd0103a460e021bae111f5':raise ValueError('history hash changed')
 if post.get('sha256')!='6ea050c2526f925a793e0f11b9262b41ab5c8c2cba6bbfe455c848cb5640fe3b':raise ValueError('post64 hash changed')
 if future.get('sha256')!='1a1e1007dd03d52e9a2ccfcf9ad79dbed98fa15c05aed9f20452485fcefb896c':raise ValueError('future hash changed')
 anchors=defaultdict(set);anchor_pdb=set();anchor_counts=Counter()
 def add(label,pdb,seqs):
  anchor_counts[label]+=1
  if pdb:anchor_pdb.add(str(pdb).lower())
  for s in seqs:anchors[req(s,f'{label}:{pdb}')].add(f'{label}:{pdb}')
 for r in hist['records']:add('historical_'+str(r.get('official_row',{}).get('split','unknown')),r.get('pdb_id'),r['sequences'])
 for r in post['payload']['records']:add('post64',r['pdb_id'],[r['target']['sequence'],r['binder']['sequence']])
 for r in future['payload']['records']:add('future18',r['pdb_id'],[r['target']['sequence'],r['binder']['sequence']])
 for comp in dock['clean_components']:
  for m in comp['members']:
   for p in m.get('direct_pdb_ids',[]):anchor_pdb.add(p.lower())
   add('dockground26',m['pdb_id'],[m['target_sequence'],m['binder_sequence']])
 anchor_items=sorted((s,sorted(labels)) for s,labels in anchors.items())
 candidates=[]
 for r in inv['records']:
  if r['status']!='SOURCE_ELIGIBLE':continue
  chains=[{'role':'binder','chain':r['binder_chain'],'sequence':req(r['binder']['sequence'],r['pdb_id']+':binder')}]
  chains += [{'role':'target','chain':x['chain'],'sequence':req(x['sequence'],r['pdb_id']+':target:'+x['chain'])} for x in r['target_chains']]
  candidates.append({'source':r['source'],'pdb_id':r['pdb_id'],'source_doi':r['source_doi'],'binder_chain':r['binder_chain'],'target_chains':[x['chain'] for x in r['target_chains']],'chains':chains})
 aligner=PairwiseAligner(mode='local',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-10,extend_gap_score=-0.5)
 checks=alignments=0;records=[]
 for c in candidates:
  direct=[c['pdb_id']] if c['pdb_id'] in anchor_pdb else []
  hits=[]
  if not direct:
   for ch in c['chains']:
    chhits=[]
    for aseq,labels in anchor_items:
     checks+=1
     if min(len(ch['sequence']),len(aseq))/max(len(ch['sequence']),len(aseq))<0.40:continue
     alignments+=1
     st=homology(ch['sequence'],aseq,aligner)
     if st:chhits.append({'role':ch['role'],'chain':ch['chain'],'anchor_labels':labels,'anchor_sequence_sha256':hashlib.sha256(aseq.encode()).hexdigest(),**st})
    hits.extend(chhits)
  tainted=bool(direct or hits)
  records.append({**c,'direct_anchor_pdb_hits':direct,'anchor_hits':hits,'anchor_tainted':tainted,'status':'ANCHOR_TAINTED' if tainted else 'ANCHOR_CLEAN'})
 clean=[r for r in records if not r['anchor_tainted']]
 seqs=sorted({ch['sequence'] for r in clean for ch in r['chains']}); seq_dsu=DSU(len(seqs)); idx={s:i for i,s in enumerate(seqs)}; pairchecks=0
 for i,a in enumerate(seqs):
  for j in range(i):
   pairchecks+=1
   if homology(a,seqs[j],aligner):seq_dsu.union(i,j)
 sc={s:seq_dsu.find(i) for s,i in idx.items()}
 cdsu=DSU(len(clean));seen={}
 for i,r in enumerate(clean):
  keys=[('pdb',r['pdb_id'])]+[('seq',sc[ch['sequence']]) for ch in r['chains']]
  for k in keys:
   if k in seen:cdsu.union(i,seen[k])
   else:seen[k]=i
 groups=defaultdict(list)
 for i,r in enumerate(clean):groups[cdsu.find(i)].append(r)
 comps=[]
 for members in groups.values():
  ids=sorted(x['pdb_id'] for x in members);comps.append({'family_id':hashlib.sha256(json.dumps(ids,separators=(',',':')).encode()).hexdigest()[:20],'members':members})
 comps.sort(key=lambda x:x['family_id'])
 summary={'schema_version':1,'status':'V3_FAMILY_GATE_PASS' if len(comps)>=5 else 'V3_FAMILY_GATE_FAIL_LT5_CLEAN_COMPONENTS','score_blind':True,'model_outputs_read':False,'novelty_claim':'NONE','inventory_sha256':INVENTORY_SHA,'counts':{'source_candidates':len(candidates),'anchor_tainted_records':sum(r['anchor_tainted'] for r in records),'anchor_clean_records':len(clean),'clean_family_components':len(comps),'anchor_sequence_count':len(anchors),'anchor_pdb_id_count':len(anchor_pdb),'candidate_anchor_pair_checks':checks,'candidate_anchor_alignments_run':alignments,'clean_candidate_pairwise_checks':pairchecks},'minimum_clean_components':5,'anchor_record_counts':dict(anchor_counts),'homology_rule':{'matrix':'BLOSUM62','gap_open':-10.0,'gap_extension':-0.5,'whole_chain_identity':0.30,'whole_chain_coverage_both':0.80,'embedded_domain_identity':0.40,'embedded_domain_min_aligned':40,'embedded_domain_shorter_coverage':0.80,'embedded_domain_longer_coverage':0.40,'length_ratio_prefilter':0.40},'guardrails':['Every binder and target chain is screened separately.','Historical validation/final records are exclusion anchors only.','Candidate family components link transitively through either partner chain.','No threshold changes after results.']}
 OUT.mkdir(parents=True,exist_ok=True);(OUT/'manifest.json').write_text(json.dumps({'summary':summary,'records':records,'clean_components':comps},indent=2,sort_keys=True));print(json.dumps(summary,sort_keys=True));
 for r in records:print(r['pdb_id'],r['status'],len(r['anchor_hits']),r['direct_anchor_pdb_hits'])
 print('components',[(x['family_id'],[m['pdb_id'] for m in x['members']]) for x in comps])
if __name__=='__main__':main()
