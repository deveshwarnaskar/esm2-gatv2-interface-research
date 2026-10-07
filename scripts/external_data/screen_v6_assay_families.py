#!/usr/bin/env python3
from __future__ import annotations
import gzip, hashlib, json
from collections import Counter, defaultdict
from pathlib import Path
from Bio.Align import PairwiseAligner, substitution_matrices

ROOT=Path(__file__).resolve().parents[2]
CAND=ROOT/'results/v6_assay_family_eligibility_20261007/candidate_inventory.json'
V2=ROOT/'results/external_binder_family_screen_v2_20261006/manifest.json'
V5=ROOT/'results/external_binder_family_screen_v5_20261006/manifest.json'
HISTORY=ROOT/'results/post_release_initial_20260930/historical_exclusion_catalog.json.gz'
POST64=[ROOT/f'results/post_release_independent_20261001/manifest.json.gz.part0{i}' for i in range(3)]
FUTURE=ROOT/'results/post_release_future_20261001/manifest.json.gz'
DOCK=ROOT/'results/dockground_successor_family_screen_20261005/family_components.json'
OUT=ROOT/'results/v6_assay_family_eligibility_20261007'
CAND_SHA='8295ee8efcbe9fb60ebf4a49fc10b2692fc1adcafa30d485408ff128b22d874b'
AA20=set('ACDEFGHIKLMNPQRSTVWY')

def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(1<<20),b''): h.update(b)
 return h.hexdigest()
def loadgz(p):
 with gzip.open(p,'rt') as f:return json.load(f)
def loadparts(ps): return json.loads(gzip.decompress(b''.join(p.read_bytes() for p in ps)).decode())
def req(s,label):
 s=(s or '').strip().upper()
 if not s or not set(s)<=AA20: raise ValueError(f'noncanonical {label}')
 return s
def hom(a,b,aln):
 if a==b:
  n=len(a); return {'identity':1.0,'aligned':n,'shorter_coverage':1.0,'longer_coverage':1.0,'whole_chain':True,'embedded_domain':n>=40}
 if min(len(a),len(b))/max(len(a),len(b))<0.40:return None
 x=next(iter(aln.align(a,b)),None)
 if x is None:return None
 n=m=0
 for (a0,a1),(b0,b1) in zip(*x.aligned):
  n+=int(a1-a0);m+=sum(u==v for u,v in zip(a[a0:a1],b[b0:b1]))
 if not n:return None
 ident=m/n;sc=n/min(len(a),len(b));lc=n/max(len(a),len(b))
 whole=ident>=.30 and n/len(a)>=.80 and n/len(b)>=.80
 dom=ident>=.40 and n>=40 and sc>=.80 and lc>=.40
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
 if sha(CAND)!=CAND_SHA: raise ValueError(f'candidate inventory changed: {sha(CAND)}')
 cand=json.load(open(CAND)); v2=json.load(open(V2)); v5=json.load(open(V5)); hist=loadgz(HISTORY); post=loadparts(POST64); future=loadgz(FUTURE); dock=json.load(open(DOCK))
 anchors=defaultdict(set); apdb=set(); acount=Counter()
 def add(label,pdb,seqs):
  acount[label]+=1
  if pdb: apdb.add(str(pdb).lower())
  for s in seqs: anchors[req(s,f'{label}:{pdb}')].add(f'{label}:{pdb}')
 for r in hist['records']:add('historical_'+str(r.get('official_row',{}).get('split','unknown')),r.get('pdb_id'),r['sequences'])
 for r in post['payload']['records']:add('post64',r['pdb_id'],[r['target']['sequence'],r['binder']['sequence']])
 for r in future['payload']['records']:add('future18',r['pdb_id'],[r['target']['sequence'],r['binder']['sequence']])
 for comp in dock['clean_components']:
  for m in comp['members']:
   for p in m.get('direct_pdb_ids',[]):apdb.add(p.lower())
   add('dockground26',m['pdb_id'],[m['target_sequence'],m['binder_sequence']])
 # Public V2/Pierce/DeepRank source records are protected against re-use, even when their prior gate failed.
 for r in v2['records']:
  add('external_v2_'+r['source'],r.get('pdb_id'),[x['sequence'] for x in r.get('binder_chains',[])]+[x['sequence'] for x in r.get('target_chains',[])])
 # V4/V5 clean independent source families are also exclusion anchors for V6 independence.
 for comp in v5['clean_union_components']:
  for m in comp['members']:
   add('external_v5_clean',m.get('pdb_id'),[x['sequence'] for x in m['chains']])
 aitems=sorted((s,sorted(labs)) for s,labs in anchors.items())
 aln=PairwiseAligner(mode='local',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-10,extend_gap_score=-0.5)
 checks=alignments=0; screened=[]
 for r in cand['records']:
  direct=[r['pdb_id']] if r.get('pdb_id') in apdb else []
  hits=[]
  if not direct:
   chains=[('binder',x['chain'],x['sequence']) for x in r['binder_chains']]+[('target',x['chain'],x['sequence']) for x in r['target_chains']]
   for role,ch,s in chains:
    s=req(s,f"{r['system_id']}:{role}:{ch}")
    for aseq,labs in aitems:
     checks+=1
     if min(len(s),len(aseq))/max(len(s),len(aseq))<.40:continue
     alignments+=1; st=hom(s,aseq,aln)
     if st: hits.append({'role':role,'chain':ch,'anchor_labels':labs,'anchor_sequence_sha256':hashlib.sha256(aseq.encode()).hexdigest(),**st})
  tainted=bool(direct or hits)
  screened.append({**r,'direct_anchor_pdb_hits':direct,'anchor_hits':hits,'anchor_tainted':tainted,'family_status':'ANCHOR_TAINTED' if tainted else 'ANCHOR_CLEAN'})
 clean=[r for r in screened if not r['anchor_tainted']]
 # Internal transitive components across every clean candidate using both partners.
 seqs=sorted({x['sequence'] for r in clean for x in r['binder_chains']+r['target_chains']}); dsu=DSU(len(seqs)); si={s:i for i,s in enumerate(seqs)}; pairchecks=0
 for i,a in enumerate(seqs):
  for j in range(i):
   pairchecks+=1
   if hom(a,seqs[j],aln): dsu.union(i,j)
 sc={s:dsu.find(i) for s,i in si.items()}; cdsu=DSU(len(clean)); seen={}
 for i,r in enumerate(clean):
  keys=[('pdb',r.get('pdb_id'))]+[('seq',sc[x['sequence']]) for x in r['binder_chains']+r['target_chains']]
  for k in keys:
   if k in seen: cdsu.union(i,seen[k])
   else: seen[k]=i
 groups=defaultdict(list)
 for i,r in enumerate(clean): groups[cdsu.find(i)].append(r)
 comps=[]
 for ms in groups.values():
  ids=sorted(x['system_id'] for x in ms); comps.append({'family_id':hashlib.sha256(json.dumps(ids,separators=(',',':')).encode()).hexdigest()[:20],'members':ms})
 comps.sort(key=lambda x:x['family_id'])
 paired_clean=[r for r in clean if r['paired_target']]
 paired_comp_ids=[]
 for c in comps:
  if any(m['paired_target'] for m in c['members']): paired_comp_ids.append(c['family_id'])
 # Primary IQDI-quality gate is stricter than metadata pairing. No current candidate source supplies verified per-variant quality control + fixed alternate-target geometry for >=5 clean systems.
 certified_primary=[]
 summary={'schema_version':1,'status':'V6_PAIRED_GATE_FAIL','score_blind_family_screen':True,'model_outputs_read':False,'outcome_values_used_for_family_selection':False,'novelty_claim':'NONE','candidate_inventory_sha256':CAND_SHA,'counts':{'candidate_records':len(screened),'anchor_clean_records':len(clean),'anchor_tainted_records':len(screened)-len(clean),'clean_transitive_family_components':len(comps),'paired_metadata_candidate_records':sum(r['paired_target'] for r in screened),'paired_anchor_clean_records':len(paired_clean),'paired_clean_family_components':len(set(paired_comp_ids)),'certified_primary_paired_systems':len(certified_primary),'abdesign_anchor_clean_records':sum(r['source']=='AbDesign' and not r['anchor_tainted'] for r in screened),'abdesign_clean_family_components':sum(any(m['source']=='AbDesign' for m in c['members']) for c in comps),'anchor_sequence_count':len(anchors),'anchor_pdb_id_count':len(apdb),'anchor_pair_checks':checks,'anchor_alignments_run':alignments,'clean_pairwise_checks':pairchecks},'minimum_primary_paired_components':5,'minimum_confirmation_components':3,'homology_rule':{'matrix':'BLOSUM62','gap_open':-10.0,'gap_extension':-0.5,'whole_chain_identity':0.30,'whole_chain_coverage_both':0.80,'embedded_domain_identity':0.40,'embedded_domain_min_aligned':40,'embedded_domain_shorter_coverage':0.80,'embedded_domain_longer_coverage':0.40,'length_ratio_prefilter':0.40},'primary_certification_failures':['de Kanter raw labels unavailable at current preprint','AbAgym is not a paired binder-mutant x target matrix','AbDesign is single-target per complex','AbBiBench/Hsu supplies two same-variant paired binder systems before family screen but no matched per-variant quality observable in the pinned normalized tables','Anthropic shared-root screen is already NO-GO for <=3-AA per-residue supervision','AB-Bind supplies three metadata-paired systems but quality control is unmeasured, geometry/assay certification is not complete, and bH1 mutations collide with ADAPT score-selected target-conditioned design prior art'],'decision':'FAIL paired >=5 independent quality-controlled fixed-backbone systems; proceed to frozen single-target fallback without changing criteria'}
 OUT.mkdir(parents=True,exist_ok=True)
 (OUT/'family_screen.json').write_text(json.dumps({'summary':summary,'records':screened,'clean_components':comps},indent=2,sort_keys=True)+'\n')
 print(json.dumps(summary,sort_keys=True))
 for r in screened: print(r['system_id'],r['family_status'],'hits',len(r['anchor_hits']),'direct',r['direct_anchor_pdb_hits'])
 print('components',[(c['family_id'],[m['system_id'] for m in c['members']]) for c in comps])
if __name__=='__main__':main()
