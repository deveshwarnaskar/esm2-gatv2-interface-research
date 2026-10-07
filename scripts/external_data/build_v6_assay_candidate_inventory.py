#!/usr/bin/env python3
from __future__ import annotations
import pandas as pd, json, hashlib
from pathlib import Path
from collections import OrderedDict
ROOT=Path(__file__).resolve().parents[2]
AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
def atomseq(p):
 d={}
 for ln in Path(p).read_text(errors='replace').splitlines():
  if not ln.startswith('ATOM  '): continue
  aa=AA3.get(ln[17:20].strip().upper())
  if not aa: continue
  ch=ln[21].strip() or '_'; rid=(ln[22:26].strip(),ln[26].strip())
  d.setdefault(ch,OrderedDict()).setdefault(rid,aa)
 return {c:''.join(v.values()) for c,v in d.items()}
def seqres(p):
 d={}
 for ln in Path(p).read_text(errors='replace').splitlines():
  if not ln.startswith('SEQRES'): continue
  c=ln[11].strip() or '_'; d.setdefault(c,[]).extend(AA3[x] for x in ln[19:70].split() if x in AA3)
 return {c:''.join(v) for c,v in d.items()}
def pdbseqs(p):
 s=seqres(p); return s if s else atomseq(p)
def main():
 records=[]
 wt=pd.read_csv(ROOT/'.scratch/v6_sources/abdesign/datasets_wt.csv')
 wt=wt[wt['dataset'].eq('AbDesign')]
 for pdb,g in wt.groupby('pdb_name',sort=True):
  r=g.iloc[0]
  records.append({'source':'AbDesign','system_id':f'abdesign:{pdb.lower()}','pdb_id':str(pdb).lower(),'paired_target':False,'binder_chains':[{'chain':'H','sequence':str(r['heavy_sequence_variable'])},{'chain':'L','sequence':str(r['light_sequence_variable'])}],'target_chains':[{'chain':str(r['orig_antigen_chain_id']),'sequence':str(r['antigen_sequence'])}],'assay':'ELISA','endpoint':'elisa_mut_to_wt_ratio'})
 for sid,pdb,conds in [('CR9114','4fqi_hlab.pdb',['H1','H3']),('CR6261','3gbn_hlab.pdb',['H1','H9'])]:
  p=ROOT/'.scratch/v6_sources/abbibench_data/complex_structure'/pdb; s=pdbseqs(p)
  records.append({'source':'AbBiBench_Hsu','system_id':f'hsu:{sid.lower()}','pdb_id':pdb.split('_')[0].lower(),'paired_target':True,'target_conditions':conds,'binder_chains':[{'chain':'H','sequence':s['H']},{'chain':'L','sequence':s['L']}],'target_chains':[{'chain':c,'sequence':s[c]} for c in s if c not in {'H','L'}],'assay':'published paired binding landscape','endpoint':'source binding_score'})
 for sid,p1,p2,assay in [('bH1','3BDY','3BE1','Phage ELISA'),('CR1','2NYY','HM_2NYY','KinExA'),('E2','3BN9','HM_3BN9','Enzymatic 2')]:
  ps=[]
  for pnm in [p1,p2]:
   p=ROOT/'.scratch/v6_sources/ab_bind'/f'{pnm}.pdb'; s=pdbseqs(p); ps.append((pnm,s))
  for ch in ['H','L']:
   if ps[0][1][ch]!=ps[1][1][ch]: raise ValueError(f'{sid} binder chain differs {ch}')
  targets=[]
  for pnm,s in ps:
   for ch,seq in s.items():
    if ch not in {'H','L'}: targets.append({'context':pnm,'chain':ch,'sequence':seq})
  records.append({'source':'AB-Bind','system_id':f'abbind:{sid.lower()}','pdb_id':p1.lower(),'paired_target':True,'target_conditions':[p1,p2],'binder_chains':[{'chain':'H','sequence':ps[0][1]['H']},{'chain':'L','sequence':ps[0][1]['L']}],'target_chains':targets,'assay':assay,'endpoint':'source paired mutation ddG/assay value; numeric outcomes not read for eligibility'})
 # AbAgym's five antibody-mutated datasets are single-target assay series. G6 occurs twice but its
 # Ang2 and VEGF tables do not contain a verified exact same-variant paired matrix, so neither is
 # promoted to paired_target=True. Structures are used only to define source families here.
 abagym_specs=[
  ('Ang2_2017_G6','4zfg','H','L',['A'],'enrichment_ratio'),
  ('VEGF_2017b_G6','4zff','H','L',['D'],'enrichment_ratio'),
  ('EGFR_2013_Cetuximab','1yy9','D','C',['A'],'~antibody_escape'),
  ('lysozyme_2019_D441','1mlc','B','A',['E'],'enrichment_ratio'),
  ('HER2_2021_trastuzumab','8pwh','B','A',['E'],'enrichment_ratio'),
 ]
 for name,pdb,h,l,tchains,endpoint in abagym_specs:
  if pdb=='4zfg': pp=ROOT/'.scratch/v6_sources/abbibench_data/complex_structure/4zfg_hla.pdb'
  elif pdb=='4zff': pp=ROOT/'.scratch/v6_sources/abbibench_data/complex_structure/4zff_hld.pdb'
  elif pdb=='1mlc': pp=ROOT/'.scratch/v6_sources/abbibench_data/complex_structure/1mlc_bae.pdb'
  else: pp=ROOT/'.scratch/v6_sources/abagym_pdb'/f'{pdb}.pdb'
  ss=pdbseqs(pp)
  records.append({'source':'AbAgym','system_id':f'abagym:{name.lower()}','pdb_id':pdb,'paired_target':False,'binder_chains':[{'chain':h,'sequence':ss[h]},{'chain':l,'sequence':ss[l]}],'target_chains':[{'chain':c,'sequence':ss[c]} for c in tchains],'assay':'heterogeneous DMS','endpoint':endpoint,'dms_name':name})
 out={'schema_version':1,'score_blind':True,'model_outputs_read':False,'outcome_values_used_for_selection':False,'novelty_claim':'NONE','records':records}
 path=ROOT/'results/v6_assay_family_eligibility_20261007'; path.mkdir(parents=True,exist_ok=True)
 (path/'candidate_inventory.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
 print('records',len(records),'paired',sum(r['paired_target'] for r in records),'sha256',hashlib.sha256((path/'candidate_inventory.json').read_bytes()).hexdigest())
if __name__=='__main__':main()
