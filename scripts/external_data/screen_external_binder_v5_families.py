#!/usr/bin/env python3
from __future__ import annotations
import gzip,hashlib,json
from collections import defaultdict,Counter
from pathlib import Path
from Bio.Align import PairwiseAligner, substitution_matrices
ROOT=Path('/home/dev/esm2-gatv2-interface-research')
V4=ROOT/'results/external_binder_family_screen_v4_20261006/manifest.json'
V5=ROOT/'results/external_binder_source_v5_inventory_20261006/source_inventory.json'
HISTORY=ROOT/'results/post_release_initial_20260930/historical_exclusion_catalog.json.gz'
POST64_PARTS=[ROOT/f'results/post_release_independent_20261001/manifest.json.gz.part0{i}' for i in range(3)]
FUTURE18=ROOT/'results/post_release_future_20261001/manifest.json.gz'
DOCK=ROOT/'results/dockground_successor_family_screen_20261005/family_components.json'
OUT=ROOT/'results/external_binder_family_screen_v5_20261006'
V4_SHA='3f35431db0da87a044ad3710c1f0f75b08e0ac4cd09533c12fd0bca72c5b7da2'
V5_SHA='6f44f7e8505eec639e0dddbadf370b4eae40d3ef4503d670c16934adf7b5dadb'
AA20=set('ACDEFGHIKLMNPQRSTVWY')
def sha(p):
 h=hashlib.sha256();
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(1<<20),b''):h.update(b)
 return h.hexdigest()
def load_gz(p):
 with gzip.open(p,'rt') as f:return json.load(f)
def load_parts(ps):return json.loads(gzip.decompress(b''.join(x.read_bytes() for x in ps)).decode())
def req(s,label):
 s=(s or '').replace('\n','').replace(' ','').upper()
 if not s or not set(s)<=AA20:raise ValueError(f'noncanonical {label}')
 return s
def hom(a,b,aln):
 if a==b:
  n=len(a);return {'identity':1.0,'aligned':n,'shorter_coverage':1.0,'longer_coverage':1.0,'whole_chain':True,'embedded_domain':n>=40}
 if min(len(a),len(b))/max(len(a),len(b))<0.40:return None
 x=next(iter(aln.align(a,b)),None)
 if x is None:return None
 aligned=matches=0
 for (a0,a1),(b0,b1) in zip(*x.aligned):
  aligned+=int(a1-a0);matches+=sum(u==v for u,v in zip(a[a0:a1],b[b0:b1]))
 if not aligned:return None
 ident=matches/aligned;sc=aligned/min(len(a),len(b));lc=aligned/max(len(a),len(b))
 whole=ident>=.30 and aligned/len(a)>=.80 and aligned/len(b)>=.80
 dom=ident>=.40 and aligned>=40 and sc>=.80 and lc>=.40
 if not(whole or dom):return None
 return {'identity':float(ident),'aligned':int(aligned),'shorter_coverage':float(sc),'longer_coverage':float(lc),'whole_chain':bool(whole),'embedded_domain':bool(dom)}
class DSU:
 def __init__(self,n):self.p=list(range(n))
 def find(self,i):
  while self.p[i]!=i:self.p[i]=self.p[self.p[i]];i=self.p[i]
  return i
 def union(self,a,b):
  a,b=self.find(a),self.find(b)
  if a!=b:self.p[b]=a

def main():
 if sha(V4)!=V4_SHA:raise ValueError('V4 family manifest changed')
 if sha(V5)!=V5_SHA:raise ValueError('V5 source inventory changed')
 v4=json.load(open(V4));v5=json.load(open(V5));hist=load_gz(HISTORY);post=load_parts(POST64_PARTS);future=load_gz(FUTURE18);dock=json.load(open(DOCK))
 if hist.get('sha256')!='507fbbb13640b3a474cf18384f0fb77aed99429130bd0103a460e021bae111f5':raise ValueError('history hash')
 if post.get('sha256')!='6ea050c2526f925a793e0f11b9262b41ab5c8c2cba6bbfe455c848cb5640fe3b':raise ValueError('post hash')
 if future.get('sha256')!='1a1e1007dd03d52e9a2ccfcf9ad79dbed98fa15c05aed9f20452485fcefb896c':raise ValueError('future hash')
 locked=[]
 expected={'7n3t','9hac','9had','9s83'}
 for comp in v4['clean_components']:
  for m in comp['members']:
   if m['pdb_id'] not in expected:raise ValueError('unexpected V4 clean record')
   locked.append(m)
 if {x['pdb_id'] for x in locked}!=expected:raise ValueError('V4 locked set changed')
 anchors=defaultdict(set);apdb=set();ac=Counter()
 def add(label,pdb,seqs):
  ac[label]+=1
  if pdb:apdb.add(str(pdb).lower())
  for s in seqs:anchors[req(s,label+':'+str(pdb))].add(label+':'+str(pdb))
 for r in hist['records']:add('historical_'+str(r.get('official_row',{}).get('split','unknown')),r.get('pdb_id'),r['sequences'])
 for r in post['payload']['records']:add('post64',r['pdb_id'],[r['target']['sequence'],r['binder']['sequence']])
 for r in future['payload']['records']:add('future18',r['pdb_id'],[r['target']['sequence'],r['binder']['sequence']])
 for comp in dock['clean_components']:
  for m in comp['members']:
   for p in m.get('direct_pdb_ids',[]):apdb.add(p.lower())
   add('dockground26',m['pdb_id'],[m['target_sequence'],m['binder_sequence']])
 anchor_items=sorted((s,sorted(labels)) for s,labels in anchors.items())
 additions=[]
 for r in v5['records']:
  if r['status']!='SOURCE_ELIGIBLE':continue
  bseq=req(r['binder_entity']['sequence'],r['pdb_id']+':binder')
  chains=[{'role':'binder','chain':'entity:'+r['binder_entity']['entity_id'],'sequence':bseq}]
  for e in r['target_entities']:
   chains.append({'role':'target','chain':'entity:'+e['entity_id'],'sequence':req(e['sequence'],r['pdb_id']+':target:'+e['entity_id'])})
  additions.append({'source':'V5_RCSB_query','pdb_id':r['pdb_id'],'title':r['title'],'binder_chain':r['selected_binder_chain'],'chains':chains})
 aln=PairwiseAligner(mode='local',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-10,extend_gap_score=-.5)
 checks=alignments=0;screen=[]
 for c in additions:
  direct=[c['pdb_id']] if c['pdb_id'] in apdb else []
  first=None
  if not direct:
   for ch in c['chains']:
    for aseq,labels in anchor_items:
     checks+=1
     if min(len(ch['sequence']),len(aseq))/max(len(ch['sequence']),len(aseq))<.40:continue
     alignments+=1;st=hom(ch['sequence'],aseq,aln)
     if st:
      first={'role':ch['role'],'chain':ch['chain'],'anchor_labels':labels,'anchor_sequence_sha256':hashlib.sha256(aseq.encode()).hexdigest(),**st};break
    if first:break
  tainted=bool(direct or first)
  screen.append({**c,'direct_anchor_pdb_hits':direct,'first_anchor_hit':first,'anchor_tainted':tainted,'family_status':'ANCHOR_TAINTED' if tainted else 'ANCHOR_CLEAN'})
 cleannew=[r for r in screen if not r['anchor_tainted']]
 # normalize locked rows to a common chain list
 union=[]
 for m in locked:
  union.append({'source':m.get('source','V4_locked'),'pdb_id':m['pdb_id'],'chains':m['chains'],'family_status':'LOCKED_V4_CLEAN'})
 union+=cleannew
 seqs=sorted({req(ch['sequence'],r['pdb_id']) for r in union for ch in r['chains']});sdsu=DSU(len(seqs));idx={s:i for i,s in enumerate(seqs)};pair=0
 for i,a in enumerate(seqs):
  for j in range(i):
   pair+=1
   if hom(a,seqs[j],aln):sdsu.union(i,j)
 sc={s:sdsu.find(i) for s,i in idx.items()};cdsu=DSU(len(union));seen={}
 for i,r in enumerate(union):
  keys=[('pdb',r['pdb_id'])]+[('seq',sc[req(ch['sequence'],r['pdb_id'])]) for ch in r['chains']]
  for k in keys:
   if k in seen:cdsu.union(i,seen[k])
   else:seen[k]=i
 groups=defaultdict(list)
 for i,r in enumerate(union):groups[cdsu.find(i)].append(r)
 comps=[]
 for ms in groups.values():
  ids=sorted(m['pdb_id'] for m in ms);comps.append({'family_id':hashlib.sha256(json.dumps(ids,separators=(',',':')).encode()).hexdigest()[:20],'members':ms})
 comps.sort(key=lambda x:x['family_id'])
 summary={'schema_version':1,'status':'V5_FAMILY_GATE_PASS' if len(comps)>=5 else 'V5_FAMILY_GATE_FAIL_LT5_CLEAN_COMPONENTS','score_blind':True,'model_outputs_read':False,'novelty_claim':'NONE','v4_family_manifest_sha256':V4_SHA,'v5_source_inventory_sha256':V5_SHA,'counts':{'locked_v4_clean_records':len(locked),'v5_source_eligible_new_records':len(additions),'v5_anchor_tainted_records':sum(x['anchor_tainted'] for x in screen),'v5_anchor_clean_records':len(cleannew),'union_clean_records':len(union),'union_clean_family_components':len(comps),'anchor_sequence_count':len(anchors),'anchor_pdb_id_count':len(apdb),'candidate_anchor_pair_checks_until_first_hit':checks,'candidate_anchor_alignments_run_until_first_hit':alignments,'union_candidate_pairwise_checks':pair},'minimum_clean_components':5,'anchor_record_counts':dict(ac),'homology_rule':{'matrix':'BLOSUM62','gap_open':-10.0,'gap_extension':-.5,'whole_chain_identity':.30,'whole_chain_coverage_both':.80,'embedded_domain_identity':.40,'embedded_domain_min_aligned':40,'embedded_domain_shorter_coverage':.80,'embedded_domain_longer_coverage':.40,'length_ratio_prefilter':.40},'guardrails':['First valid anchor hit excludes a record; every non-hit exhausts all protected anchors.','All official target protein entities are conservatively screened.','V4 clean records are locked, and V1-V4 exclusions remain closed.','Historical validation/final records are exclusion anchors only.','Transitive candidate-family linkage is recomputed across the union.','No threshold changes after results.']}
 OUT.mkdir(parents=True,exist_ok=True);(OUT/'manifest.json').write_text(json.dumps({'summary':summary,'locked_v4_records':locked,'v5_screened_records':screen,'clean_components':comps},indent=2,sort_keys=True));print(json.dumps(summary,sort_keys=True));
 for x in screen:print(x['pdb_id'],x['family_status'],x['direct_anchor_pdb_hits'],x['first_anchor_hit'] and (x['first_anchor_hit']['role'],x['first_anchor_hit']['anchor_labels'],round(x['first_anchor_hit']['identity'],3)))
 print('COMPONENTS',[(c['family_id'],[m['pdb_id'] for m in c['members']]) for c in comps])
if __name__=='__main__':main()
