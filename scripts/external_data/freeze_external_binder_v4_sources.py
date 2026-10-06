#!/usr/bin/env python3
from pathlib import Path
import hashlib,json
ROOT=Path('/home/dev/esm2-gatv2-interface-research');SRC=ROOT/'.scratch/v4_pdb';OUT=ROOT/'results/external_binder_source_v4_20261006'
AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
SPECS={
 '9S83':{'binder':['A'],'targets':[['B']]},
 '43NO':{'binder':['A','B','E','F'],'targets':[['C'],['D'],['G'],['H']]},
 '23WU':{'binder':['C','D'],'targets':[['A'],['B']]},
 '8ZNL':{'binder':['A','C','E','G'],'targets':[['B'],['D'],['F'],['H']]},
 '9MF4':{'binder':['B'],'targets':[['A']]},
}
def sha(p):
 h=hashlib.sha256();
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(1<<20),b''):h.update(b)
 return h.hexdigest()
def parse(p):
 chains={}
 for line in p.read_text(errors='replace').splitlines():
  if not line.startswith('ATOM  ') or line[16] not in (' ','A'):continue
  aa=AA3.get(line[17:20].strip().upper())
  if not aa:continue
  ch=line[21].strip() or '_';rid=(int(line[22:26]),line[26].strip());atom=line[12:16].strip()
  if atom.startswith('H'):continue
  try:xyz=(float(line[30:38]),float(line[38:46]),float(line[46:54]))
  except:continue
  r=chains.setdefault(ch,{}).setdefault(rid,{'aa':aa,'atoms':{}});r['atoms'].setdefault(atom,xyz)
 return chains
def summary(c):
 ks=sorted(c);seq=''.join(c[k]['aa'] for k in ks);complete=sum(all(a in c[k]['atoms'] for a in ('N','CA','C','O')) for k in ks)
 return {'residue_count':len(ks),'sequence':seq,'n_ca_c_o_complete_count':complete,'all_n_ca_c_o_complete':complete==len(ks),'residue_ids':[[k[0],k[1]] for k in ks]}
def d2(a,b):return sum((x-y)**2 for x,y in zip(a,b))
def contacts(chains,b,tg,cut=5.0):
 bs=[x for r in chains[b].values() for x in r['atoms'].values()];ts=[x for ch in tg for r in chains[ch].values() for x in r['atoms'].values()];c2=cut*cut;n=0
 for x in bs:
  for y in ts:
   if d2(x,y)<=c2:n+=1
 return n
def main():
 rec=[];rej=[]
 for pdb,spec in SPECS.items():
  p=SRC/(pdb.lower()+'.pdb')
  if not p.exists():rej.append({'pdb_id':pdb.lower(),'reason':'official_pdb_missing'});continue
  ch=parse(p);comb=[]
  for b in spec['binder']:
   for tg in spec['targets']:
    if b in ch and all(x in ch for x in tg):comb.append((contacts(ch,b,tg),b,tuple(tg)))
  if not comb:rej.append({'pdb_id':pdb.lower(),'reason':'declared_chains_missing'});continue
  comb.sort(key=lambda x:(-x[0],x[1],x[2]));n,b,tg=comb[0];bs=summary(ch[b]);ts=[{'chain':x,**summary(ch[x])} for x in tg];reasons=[]
  if n<=0:reasons.append('no_native_5A_contact')
  if not bs['all_n_ca_c_o_complete']:reasons.append('binder_incomplete_N_CA_C_O')
  if not all(x['all_n_ca_c_o_complete'] for x in ts):reasons.append('target_incomplete_N_CA_C_O')
  rec.append({'pdb_id':pdb.lower(),'source':'RCSB_official_V4','pdb_url':f'https://files.rcsb.org/download/{pdb}.pdb','pdb_sha256':sha(p),'source_chain_options':spec,'binder_chain':b,'binder':bs,'target_chains':ts,'native_heavy_atom_pairs_le_5A':n,'status':'SOURCE_ELIGIBLE' if not reasons else 'SOURCE_REJECTED','reasons':reasons})
 summary0={'schema_version':1,'date':'2026-10-06','status':'V4_SOURCE_ADDITIONS_FROZEN_BEFORE_FAMILY_SCREEN','score_blind':True,'model_outputs_read':False,'novelty_claim':'NONE','locked_v3_clean_pdbs':['7n3t','9hac','9had'],'counts':{'declared_additions':5,'parsed_additions':len(rec),'source_eligible_additions':sum(r['status']=='SOURCE_ELIGIBLE' for r in rec),'source_rejected_additions':sum(r['status']!='SOURCE_ELIGIBLE' for r in rec)+len(rej)},'minimum_total_clean_components':5,'guardrails':['V3 exclusions remain closed.','Every target and binder chain must pass unchanged protected family/domain screening.','No model score is read.','No family threshold is relaxed after results.']}
 OUT.mkdir(parents=True,exist_ok=True);(OUT/'source_inventory.json').write_text(json.dumps({'summary':summary0,'records':rec,'source_rejections':rej},indent=2,sort_keys=True));print(json.dumps(summary0,sort_keys=True));[(print(r['pdb_id'],r['binder_chain'],[x['chain'] for x in r['target_chains']],r['native_heavy_atom_pairs_le_5A'],r['status'])) for r in rec]
if __name__=='__main__':main()
