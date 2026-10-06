#!/usr/bin/env python3
from __future__ import annotations
import gzip, hashlib, json
from collections import defaultdict, Counter
from pathlib import Path
from Bio.Align import PairwiseAligner, substitution_matrices

ROOT=Path('/home/dev/esm2-gatv2-interface-research')
V3=ROOT/'results/external_binder_family_screen_v3_20261006/manifest.json'
V4SRC=ROOT/'results/external_binder_source_v4_20261006/source_inventory.json'
HISTORY=ROOT/'results/post_release_initial_20260930/historical_exclusion_catalog.json.gz'
POST64_PARTS=[ROOT/f'results/post_release_independent_20261001/manifest.json.gz.part0{i}' for i in range(3)]
FUTURE18=ROOT/'results/post_release_future_20261001/manifest.json.gz'
DOCKGROUND=ROOT/'results/dockground_successor_family_screen_20261005/family_components.json'
OUT=ROOT/'results/external_binder_family_screen_v4_20261006'
V3_SHA='93530a316be18feb4817f107fc16f996671d83ee7a97506ee4a2dbc63ab5a809'
V4SRC_SHA='92c3806e558b6f4ec9746c629fd31610849f1c99b1b815400ad7357bd3399800'
AA20=set('ACDEFGHIKLMNPQRSTVWY')

def sha_file(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    return h.hexdigest()
def load_gz(p):
    with gzip.open(p,'rt') as f:return json.load(f)
def load_parts(parts):
    return json.loads(gzip.decompress(b''.join(p.read_bytes() for p in parts)).decode())
def req(s,label):
    s=(s or '').strip().upper()
    if not s or not set(s)<=AA20: raise ValueError(f'noncanonical sequence {label}')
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
    if sha_file(V3)!=V3_SHA:raise ValueError('V3 family manifest changed')
    if sha_file(V4SRC)!=V4SRC_SHA:raise ValueError('V4 source inventory changed')
    v3=json.load(open(V3));v4=json.load(open(V4SRC));hist=load_gz(HISTORY);post=load_parts(POST64_PARTS);future=load_gz(FUTURE18);dock=json.load(open(DOCKGROUND))
    if hist.get('sha256')!='507fbbb13640b3a474cf18384f0fb77aed99429130bd0103a460e021bae111f5':raise ValueError('history hash changed')
    if post.get('sha256')!='6ea050c2526f925a793e0f11b9262b41ab5c8c2cba6bbfe455c848cb5640fe3b':raise ValueError('post64 hash changed')
    if future.get('sha256')!='1a1e1007dd03d52e9a2ccfcf9ad79dbed98fa15c05aed9f20452485fcefb896c':raise ValueError('future hash changed')
    locked=[]
    for comp in v3['clean_components']:
        for m in comp['members']:
            if m['pdb_id'] not in {'7n3t','9hac','9had'}:raise ValueError('unexpected V3 clean set')
            locked.append({'source':'V3_locked_clean','pdb_id':m['pdb_id'],'source_doi':m.get('source_doi'),'binder_chain':m['binder_chain'],'target_chains':m['target_chains'],'chains':m['chains'],'family_status':'LOCKED_V3_CLEAN'})
    if sorted(x['pdb_id'] for x in locked)!=['7n3t','9hac','9had']:raise ValueError('V3 locked set changed')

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

    additions=[]
    for r in v4['records']:
        if r['status']!='SOURCE_ELIGIBLE':continue
        chains=[{'role':'binder','chain':r['binder_chain'],'sequence':req(r['binder']['sequence'],r['pdb_id']+':binder')}]
        chains += [{'role':'target','chain':x['chain'],'sequence':req(x['sequence'],r['pdb_id']+':target:'+x['chain'])} for x in r['target_chains']]
        additions.append({'source':'V4_RCSB','pdb_id':r['pdb_id'],'binder_chain':r['binder_chain'],'target_chains':[x['chain'] for x in r['target_chains']],'chains':chains})
    if len(additions)!=5:raise ValueError('V4 addition count changed')
    aligner=PairwiseAligner(mode='local',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-10,extend_gap_score=-0.5)
    checks=alignments=0;screened=[]
    for c in additions:
        direct=[c['pdb_id']] if c['pdb_id'] in anchor_pdb else []
        hits=[]
        if not direct:
            for ch in c['chains']:
                for aseq,labels in anchor_items:
                    checks+=1
                    if min(len(ch['sequence']),len(aseq))/max(len(ch['sequence']),len(aseq))<0.40:continue
                    alignments+=1
                    st=homology(ch['sequence'],aseq,aligner)
                    if st:hits.append({'role':ch['role'],'chain':ch['chain'],'anchor_labels':labels,'anchor_sequence_sha256':hashlib.sha256(aseq.encode()).hexdigest(),**st})
        tainted=bool(direct or hits)
        screened.append({**c,'direct_anchor_pdb_hits':direct,'anchor_hits':hits,'anchor_tainted':tainted,'family_status':'ANCHOR_TAINTED' if tainted else 'ANCHOR_CLEAN'})
    new_clean=[r for r in screened if not r['anchor_tainted']]
    union=locked+new_clean
    seqs=sorted({ch['sequence'] for r in union for ch in r['chains']}); sdsu=DSU(len(seqs));idx={s:i for i,s in enumerate(seqs)};pairchecks=0
    for i,a in enumerate(seqs):
        for j in range(i):
            pairchecks+=1
            if homology(a,seqs[j],aligner):sdsu.union(i,j)
    sc={s:sdsu.find(i) for s,i in idx.items()}
    cdsu=DSU(len(union));seen={}
    for i,r in enumerate(union):
        keys=[('pdb',r['pdb_id'])]+[('seq',sc[ch['sequence']]) for ch in r['chains']]
        for k in keys:
            if k in seen:cdsu.union(i,seen[k])
            else:seen[k]=i
    groups=defaultdict(list)
    for i,r in enumerate(union):groups[cdsu.find(i)].append(r)
    comps=[]
    for members in groups.values():
        ids=sorted(x['pdb_id'] for x in members); comps.append({'family_id':hashlib.sha256(json.dumps(ids,separators=(',',':')).encode()).hexdigest()[:20],'members':members})
    comps.sort(key=lambda x:x['family_id'])
    summary={'schema_version':1,'status':'V4_FAMILY_GATE_PASS' if len(comps)>=5 else 'V4_FAMILY_GATE_FAIL_LT5_CLEAN_COMPONENTS','score_blind':True,'model_outputs_read':False,'novelty_claim':'NONE','v3_manifest_sha256':V3_SHA,'v4_source_inventory_sha256':V4SRC_SHA,'counts':{'locked_v3_clean_records':len(locked),'v4_source_eligible_additions':len(additions),'v4_anchor_tainted_additions':sum(r['anchor_tainted'] for r in screened),'v4_anchor_clean_additions':len(new_clean),'union_clean_records':len(union),'union_clean_family_components':len(comps),'anchor_sequence_count':len(anchors),'anchor_pdb_id_count':len(anchor_pdb),'v4_candidate_anchor_pair_checks':checks,'v4_candidate_anchor_alignments_run':alignments,'union_pairwise_checks':pairchecks},'minimum_clean_components':5,'anchor_record_counts':dict(anchor_counts),'homology_rule':{'matrix':'BLOSUM62','gap_open':-10.0,'gap_extension':-0.5,'whole_chain_identity':0.30,'whole_chain_coverage_both':0.80,'embedded_domain_identity':0.40,'embedded_domain_min_aligned':40,'embedded_domain_shorter_coverage':0.80,'embedded_domain_longer_coverage':0.40,'length_ratio_prefilter':0.40},'guardrails':['All V3 exclusions remain closed.','Locked V3 clean records are carried forward without model-score reselection.','Every V4 binder and target chain is screened separately against unchanged anchors.','Historical validation/final records are exclusion anchors only.','Transitive candidate-family linkage is recomputed across locked V3 plus clean V4 additions.','No threshold changes after results.']}
    OUT.mkdir(parents=True,exist_ok=True);(OUT/'manifest.json').write_text(json.dumps({'summary':summary,'locked_v3_records':locked,'v4_screened_additions':screened,'clean_components':comps},indent=2,sort_keys=True));print(json.dumps(summary,sort_keys=True));
    for r in screened: print(r['pdb_id'],r['family_status'],len(r['anchor_hits']),r['direct_anchor_pdb_hits'])
    print('components',[(c['family_id'],[m['pdb_id'] for m in c['members']]) for c in comps])
if __name__=='__main__':main()
