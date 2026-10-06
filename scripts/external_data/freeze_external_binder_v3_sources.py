#!/usr/bin/env python3
from pathlib import Path
import hashlib, json, math

ROOT=Path('/home/dev/esm2-gatv2-interface-research')
SRC=ROOT/'.scratch/v3_pdb'
OUT=ROOT/'results/external_binder_source_v3_20261006'
AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
SOURCES={
 'cao2022':{'doi':'10.1038/s41586-022-04654-9','records':{
  '7N1J':{'target_groups':[['A'],['C']],'binder_chains':['B','D']},
  '7N3T':{'target_groups':[['A'],['B']],'binder_chains':['C','D']},
  '7OPB':{'target_groups':[['A'],['B'],['C']],'binder_chains':['D','E','F']},
  '7RDH':{'target_groups':[['A','B'],['C','D'],['E','F']],'binder_chains':['G','H']},}},
 'bindcraft2025':{'doi':'10.1038/s41586-025-09429-6','records':{
  '9HAC':{'target_groups':[['A'],['C']],'binder_chains':['B','D']},
  '9HAD':{'target_groups':[['A'],['B']],'binder_chains':['C','D']},
  '9HAE':{'target_groups':[['A'],['C']],'binder_chains':['B','D']},}},
 'beta_pairing2025':{'doi':'10.1038/s41467-025-67866-3','records':{
  '9H71':{'target_groups':[['A'],['B']],'binder_chains':['C','D']},
  '9BK6':{'target_groups':[['B']],'binder_chains':['A']},}},
}

def sha(p):
 h=hashlib.sha256();
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(1<<20),b''):h.update(b)
 return h.hexdigest()

def parse_pdb(path):
 chains={}
 for line in path.read_text(errors='replace').splitlines():
  if not line.startswith('ATOM  '):continue
  if line[16] not in (' ','A'):continue
  resn=line[17:20].strip().upper(); aa=AA3.get(resn)
  if not aa:continue
  ch=line[21].strip() or '_'; rid=(int(line[22:26]),line[26].strip())
  atom=line[12:16].strip();
  if atom.startswith('H'):continue
  try:xyz=(float(line[30:38]),float(line[38:46]),float(line[46:54]))
  except:continue
  c=chains.setdefault(ch,{}); r=c.setdefault(rid,{'aa':aa,'resn':resn,'atoms':{}})
  if r['aa']!=aa:raise ValueError(f'inconsistent residue {path}:{ch}:{rid}')
  r['atoms'].setdefault(atom,xyz)
 return chains

def chain_summary(c):
 keys=sorted(c)
 seq=''.join(c[k]['aa'] for k in keys)
 complete=sum(all(a in c[k]['atoms'] for a in ('N','CA','C','O')) for k in keys)
 return {'residue_count':len(keys),'sequence':seq,'n_ca_c_o_complete_count':complete,'all_n_ca_c_o_complete':complete==len(keys),'residue_ids':[[k[0],k[1]] for k in keys]}

def d2(a,b):return sum((x-y)**2 for x,y in zip(a,b))
def contact_pairs(chains,binder,target_group,cut=5.0):
 b=[xyz for r in chains[binder].values() for xyz in r['atoms'].values()]
 t=[xyz for ch in target_group for r in chains[ch].values() for xyz in r['atoms'].values()]
 c2=cut*cut; n=0
 for x in b:
  for y in t:
   if d2(x,y)<=c2:n+=1
 return n

def main():
 records=[]; rejects=[]
 for source,meta in SOURCES.items():
  for pdb,spec in meta['records'].items():
   p=SRC/(pdb.lower()+'.pdb')
   if not p.exists():
    rejects.append({'source':source,'pdb_id':pdb,'reason':'official_pdb_file_missing'});continue
   chains=parse_pdb(p)
   combos=[]
   for b in spec['binder_chains']:
    for tg in spec['target_groups']:
     if b not in chains or any(ch not in chains for ch in tg):continue
     combos.append((contact_pairs(chains,b,tg),b,tuple(tg)))
   if not combos:
    rejects.append({'source':source,'pdb_id':pdb,'reason':'no_declared_chain_combination_present'});continue
   combos.sort(key=lambda x:(-x[0],x[1],x[2])); contacts,binder,tg=combos[0]
   bsum=chain_summary(chains[binder]); ts=[{'chain':ch,**chain_summary(chains[ch])} for ch in tg]
   reasons=[]
   if contacts<=0:reasons.append('no_native_heavy_contact_under_5A')
   if not bsum['all_n_ca_c_o_complete']:reasons.append('binder_incomplete_N_CA_C_O')
   if not all(x['all_n_ca_c_o_complete'] for x in ts):reasons.append('target_incomplete_N_CA_C_O')
   rec={'source':source,'source_doi':meta['doi'],'pdb_id':pdb.lower(),'pdb_url':f'https://files.rcsb.org/download/{pdb}.pdb','pdb_sha256':sha(p),'selection_rule':'max_5A_heavy_atom_contact_pair_among_source_declared_duplicate_copies_tie_lexicographic','native_heavy_atom_pairs_le_5A':contacts,'binder_chain':binder,'binder':bsum,'target_chains':ts,'source_chain_options':spec,'status':'SOURCE_ELIGIBLE' if not reasons else 'SOURCE_REJECTED','reasons':reasons}
   records.append(rec)
 summary={'schema_version':1,'date':'2026-10-06','status':'V3_SOURCE_INVENTORY_FROZEN_BEFORE_FAMILY_SCREEN','score_blind':True,'model_outputs_read':False,'novelty_claim':'NONE','sources':{k:{'doi':v['doi'],'record_count':len(v['records'])} for k,v in SOURCES.items()},'counts':{'declared_records':sum(len(v['records']) for v in SOURCES.values()),'parsed_records':len(records),'source_eligible':sum(r['status']=='SOURCE_ELIGIBLE' for r in records),'source_rejected':sum(r['status']!='SOURCE_ELIGIBLE' for r in records)+len(rejects)},'predeclared_source_exclusions':['7N1K is an unbound de novo FGFR binder structure, not a target-binder complex.','7S5B is an unbound IL7R binder structure, not a target-binder complex.','9HAF is a second crystal form of the same DerF7_b2/Der f 7 pair as 9HAE and is not counted as a separate source record.'],'guardrails':['No model probability or score is read.','Historical validation/final records remain exclusion anchors only in the next gate.','Both target and binder chain sequences must pass the unchanged project family/domain screen.','Minimum five clean transitive family components is frozen before family screening.']}
 OUT.mkdir(parents=True,exist_ok=True)
 (OUT/'source_inventory.json').write_text(json.dumps({'summary':summary,'records':records,'source_rejections':rejects},indent=2,sort_keys=True))
 print(json.dumps(summary,sort_keys=True))
 for r in records:print(r['pdb_id'],r['binder_chain'],[x['chain'] for x in r['target_chains']],r['native_heavy_atom_pairs_le_5A'],r['status'],r['reasons'])
if __name__=='__main__':main()
