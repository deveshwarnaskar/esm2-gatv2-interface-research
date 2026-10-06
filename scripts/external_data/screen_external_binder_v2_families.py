#!/usr/bin/env python3
from __future__ import annotations
import gzip, hashlib, json
from collections import defaultdict, Counter
from pathlib import Path
from Bio.Align import PairwiseAligner, substitution_matrices

ROOT=Path('/home/dev/esm2-gatv2-interface-research')
INVENTORY=ROOT/'results/external_binder_source_v2_20261006/source_inventory.json'
HISTORY=ROOT/'results/post_release_initial_20260930/historical_exclusion_catalog.json.gz'
POST64_PARTS=[ROOT/f'results/post_release_independent_20261001/manifest.json.gz.part0{i}' for i in range(3)]
FUTURE18=ROOT/'results/post_release_future_20261001/manifest.json.gz'
DOCKGROUND=ROOT/'results/dockground_successor_family_screen_20261005/family_components.json'
OUT=ROOT/'results/external_binder_family_screen_v2_20261006'
INVENTORY_SHA='e0fa2980f22e66b63734fb7ab270ff549540e9d305408fbd0420d70e5a1aa44f'
AA20=set('ACDEFGHIKLMNPQRSTVWY')


def sha_file(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()

def load_gz(p):
    with gzip.open(p,'rt') as f:return json.load(f)

def load_parts(parts):
    raw=b''.join(p.read_bytes() for p in parts)
    return json.loads(gzip.decompress(raw).decode())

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
    ident=matches/aligned; sc=aligned/min(len(a),len(b)); lc=aligned/max(len(a),len(b))
    whole=ident>=0.30 and aligned/len(a)>=0.80 and aligned/len(b)>=0.80
    dom=ident>=0.40 and aligned>=40 and sc>=0.80 and lc>=0.40
    if not (whole or dom):return None
    return dict(identity=float(ident),aligned=int(aligned),shorter_coverage=float(sc),longer_coverage=float(lc),whole_chain=bool(whole),embedded_domain=bool(dom))

class DSU:
    def __init__(self,n):self.p=list(range(n))
    def find(self,i):
        while self.p[i]!=i:
            self.p[i]=self.p[self.p[i]];i=self.p[i]
        return i
    def union(self,a,b):
        a,b=self.find(a),self.find(b)
        if a!=b:self.p[b]=a


def main():
    if sha_file(INVENTORY)!=INVENTORY_SHA: raise ValueError('V2 source inventory changed')
    inv=json.load(open(INVENTORY))
    hist=load_gz(HISTORY);post=load_parts(POST64_PARTS);future=load_gz(FUTURE18);dock=json.load(open(DOCKGROUND))
    if hist.get('sha256')!='507fbbb13640b3a474cf18384f0fb77aed99429130bd0103a460e021bae111f5':raise ValueError('history canonical hash changed')
    if post.get('sha256')!='6ea050c2526f925a793e0f11b9262b41ab5c8c2cba6bbfe455c848cb5640fe3b':raise ValueError('post64 canonical hash changed')
    if future.get('sha256')!='1a1e1007dd03d52e9a2ccfcf9ad79dbed98fa15c05aed9f20452485fcefb896c':raise ValueError('future canonical hash changed')

    anchors=defaultdict(set);anchor_pdb=set();anchor_counts=Counter()
    def add(label,pdb,seqs):
        anchor_counts[label]+=1
        if pdb:anchor_pdb.add(str(pdb).lower())
        for s in seqs:anchors[req(s,f'anchor {label}:{pdb}')].add(f'{label}:{pdb}')
    for r in hist['records']:
        sp=str(r.get('official_row',{}).get('split','unknown'));add('historical_'+sp,r.get('pdb_id'),r['sequences'])
    for r in post['payload']['records']:add('post64',r['pdb_id'],[r['target']['sequence'],r['binder']['sequence']])
    for r in future['payload']['records']:add('future18',r['pdb_id'],[r['target']['sequence'],r['binder']['sequence']])
    for comp in dock['clean_components']:
        for m in comp['members']:
            for p in m.get('direct_pdb_ids',[]):anchor_pdb.add(p.lower())
            add('dockground26',m['pdb_id'],[m['target_sequence'],m['binder_sequence']])

    # A valid hit is sufficient to reject. Prioritize the already-protected 8RZ0
    # antibody anchor only as a compute shortcut; non-hits continue through every anchor.
    anchor_items=[]
    preferred=[];rest=[]
    for s,labels in anchors.items():
        item=(s,sorted(labels))
        if any(x.lower()=='post64:8rz0' for x in labels):preferred.append(item)
        else:rest.append(item)
    anchor_items=preferred+sorted(rest,key=lambda x:x[0])
    if not preferred:raise ValueError('expected protected post64:8RZ0 anchor missing')

    candidates=[];source_rejections=[]
    for r in inv['pierce']['records']:
        chains=list(r['binder_chains'].values())+list(r['target_chains'].values())
        reasons=[]
        if not all(c['all_n_ca_c_o_complete'] for c in chains):reasons.append('source_incomplete_N_CA_C_O')
        if any('X' in c['sequence'] for c in chains):reasons.append('source_noncanonical_sequence')
        if reasons:
            source_rejections.append({'source':'Pierce5.5','case_id':r['case_id'],'reasons':reasons});continue
        candidates.append({'source':'Pierce5.5','case_id':r['case_id'],'pdb_id':r['case_id'].lower(),'binder_chains':[{'chain':k,'sequence':req(v['sequence'],r['case_id']+':binder:'+k)} for k,v in r['binder_chains'].items()],'target_chains':[{'chain':k,'sequence':req(v['sequence'],r['case_id']+':target:'+k)} for k,v in r['target_chains'].items()],'representation':'original_bound_chain_split'})
    for r in inv['deeprank_ab']['records']:
        chains=r['chains'];reasons=[]
        if not all(c['all_n_ca_c_o_complete'] for c in chains.values()):reasons.append('source_incomplete_N_CA_C_O')
        if any('X' in c['sequence'] for c in chains.values()):reasons.append('source_noncanonical_sequence')
        if set(chains)!={'A','B'}:reasons.append('unexpected_source_chain_set')
        if reasons:
            source_rejections.append({'source':'DeepRank-Ab','case_id':r['case_id'],'reasons':reasons});continue
        candidates.append({'source':'DeepRank-Ab','case_id':r['case_id'],'pdb_id':r['case_id'].lower(),'binder_chains':[{'chain':'A','sequence':req(chains['A']['sequence'],r['case_id']+':binder:A')}],'target_chains':[{'chain':'B','sequence':req(chains['B']['sequence'],r['case_id']+':target:B')}],'representation':'processed_matched_A_binder_B_target_nonhit_requires_original_chain_rescreen'})

    aligner=PairwiseAligner(mode='local',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-10,extend_gap_score=-0.5)
    checks=alignments=0
    records=[]
    for i,c in enumerate(candidates,1):
        direct=[c['pdb_id']] if c['pdb_id'] in anchor_pdb else []
        first_hits=[]
        if not direct:
            for role in ('binder_chains','target_chains'):
                for ch in c[role]:
                    hit=None
                    for aseq,labels in anchor_items:
                        checks+=1
                        if min(len(ch['sequence']),len(aseq))/max(len(ch['sequence']),len(aseq))<0.40:continue
                        alignments+=1
                        st=homology(ch['sequence'],aseq,aligner)
                        if st:
                            hit={'role':'binder' if role=='binder_chains' else 'target','chain':ch['chain'],'anchor_labels':labels,'anchor_sequence_sha256':hashlib.sha256(aseq.encode()).hexdigest(),**st};break
                    if hit:first_hits.append(hit);break
                if first_hits:break
        tainted=bool(direct or first_hits)
        status='ANCHOR_TAINTED' if tainted else ('PROVISIONAL_CLEAN_REQUIRES_ORIGINAL_CHAIN_RESCREEN' if c['source']=='DeepRank-Ab' else 'ANCHOR_CLEAN')
        records.append({**c,'direct_anchor_pdb_hits':direct,'first_anchor_hits':first_hits,'anchor_tainted':tainted,'status':status})
        if i%200==0:print(json.dumps({'screened':i,'total':len(candidates),'checks':checks,'alignments':alignments}),flush=True)

    clean=[r for r in records if r['status']=='ANCHOR_CLEAN']
    provisional=[r for r in records if r['status'].startswith('PROVISIONAL_CLEAN')]
    # Build transitive components among genuinely anchor-clean Pierce records. DeepRank
    # non-hits would require original chain re-screen before entering this step.
    seqs=sorted({x['sequence'] for r in clean for x in r['binder_chains']+r['target_chains']})
    comp_checks=0
    seq_dsu=DSU(len(seqs));index={s:i for i,s in enumerate(seqs)}
    for i,a in enumerate(seqs):
        for j in range(i):
            comp_checks+=1
            if homology(a,seqs[j],aligner):seq_dsu.union(i,j)
    seq_comp={s:seq_dsu.find(i) for s,i in index.items()}
    c_dsu=DSU(len(clean));seen={}
    for i,r in enumerate(clean):
        keys=[('pdb',r['pdb_id'])]+[('seq',seq_comp[x['sequence']]) for x in r['binder_chains']+r['target_chains']]
        for k in keys:
            if k in seen:c_dsu.union(i,seen[k])
            else:seen[k]=i
    groups=defaultdict(list)
    for i,r in enumerate(clean):groups[c_dsu.find(i)].append(r)
    components=[]
    for members in groups.values():
        ids=sorted(f"{m['source']}:{m['case_id']}" for m in members)
        components.append({'family_id':hashlib.sha256(json.dumps(ids,separators=(',',':')).encode()).hexdigest()[:20],'members':members})
    components.sort(key=lambda x:x['family_id'])

    summary={'schema_version':1,'status':'V2_FAMILY_GATE_PASS' if len(components)>=5 else 'V2_FAMILY_GATE_FAIL_LT5_CLEAN_COMPONENTS','score_blind':True,'model_outputs_read':False,'novelty_claim':'NONE','inventory_sha256':INVENTORY_SHA,'counts':{'source_candidates_after_coordinate_gate':len(candidates),'source_rejections':len(source_rejections),'pierce_candidates':sum(c['source']=='Pierce5.5' for c in candidates),'deeprank_candidates':sum(c['source']=='DeepRank-Ab' for c in candidates),'anchor_tainted_records':sum(r['anchor_tainted'] for r in records),'anchor_clean_pierce_records':len(clean),'provisional_clean_deeprank_records':len(provisional),'clean_family_components':len(components),'anchor_sequence_count':len(anchors),'anchor_pdb_id_count':len(anchor_pdb),'anchor_pair_checks_until_first_hit':checks,'anchor_alignments_run_until_first_hit':alignments,'candidate_pairwise_checks_for_clean_components':comp_checks},'minimum_clean_components':5,'anchor_record_counts':dict(anchor_counts),'homology_rule':{'matrix':'BLOSUM62','gap_open':-10.0,'gap_extension':-0.5,'whole_chain_identity':0.30,'whole_chain_coverage_both':0.80,'embedded_domain_identity':0.40,'embedded_domain_min_aligned':40,'embedded_domain_shorter_coverage':0.80,'embedded_domain_longer_coverage':0.40,'length_ratio_prefilter':0.40},'guardrails':['A first valid anchor hit is sufficient to exclude; search order cannot create a false clearance because all non-hits continue through every anchor.','DeepRank-Ab processed-representation non-hits are provisional only and require original chain-separated rescreening.','Historical validation/final records are exclusion anchors only; no model score is read.','No family threshold is relaxed after results.']}
    OUT.mkdir(parents=True,exist_ok=True)
    (OUT/'manifest.json').write_text(json.dumps({'summary':summary,'source_rejections':source_rejections,'records':records,'clean_components':components},indent=2,sort_keys=True))
    print(json.dumps(summary['counts'],sort_keys=True));print(summary['status'])

if __name__=='__main__':main()
