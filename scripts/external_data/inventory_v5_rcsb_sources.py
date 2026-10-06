#!/usr/bin/env python3
from __future__ import annotations
import hashlib, json, re, urllib.request, urllib.error, time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT=Path('/home/dev/esm2-gatv2-interface-research')
QUERY=ROOT/'results/external_binder_source_v5_query_20261006/query_freeze.json'
OUT=ROOT/'results/external_binder_source_v5_inventory_20261006'
CACHE=ROOT/'.scratch/v5_rcsb_coords'
QUERY_SHA='6b6939317c1cc95d2492c489f84a463b1a8ffa0e30fbce7db6cc3e94dcff390a'
CUTOFF='2026-10-06'
AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
AA20=set(AA3.values())
BINDER_RE=re.compile(r'\b(?:mini[- ]?binder|binder|binding protein)\b',re.I)
EXCLUDE_RE=re.compile(r'\b(?:antibody|immunoglobulin|nanobody|vhh|fab|scfv)\b',re.I)
PRIOR={x.lower() for x in ['7N1J','7N1K','7N3T','7OPB','7RDH','7S5B','9HAC','9HAD','9HAE','9HAF','9H71','9BK6','9S83','43NO','23WU','8ZNL','9MF4']}

def sha_bytes(b):return hashlib.sha256(b).hexdigest()
def sha_file(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(1<<20),b''):h.update(b)
 return h.hexdigest()
def fetch_json(url,tries=3):
 last=None
 for i in range(tries):
  try:
   req=urllib.request.Request(url,headers={'Accept':'application/json','User-Agent':'esm2-gatv2-interface-research-score-blind-audit/1.0'})
   with urllib.request.urlopen(req,timeout=45) as h:return json.load(h)
  except Exception as e:last=e;time.sleep(0.5*(i+1))
 raise last
def get_meta(pdb):
 entry=fetch_json(f'https://data.rcsb.org/rest/v1/core/entry/{pdb}')
 eids=entry.get('rcsb_entry_container_identifiers',{}).get('polymer_entity_ids',[]) or []
 ents=[]
 for eid in eids:
  ent=fetch_json(f'https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb}/{eid}')
  ents.append(ent)
 return entry,ents

def norm_seq(s):
 s=re.sub(r'\s+','',s or '').upper()
 return s if s and set(s)<=AA20 else None

def polymer_row(ent):
 ids=ent.get('rcsb_polymer_entity_container_identifiers',{})
 poly=ent.get('entity_poly',{})
 desc=(ent.get('rcsb_polymer_entity',{}) or {}).get('pdbx_description') or ''
 seq=norm_seq(poly.get('pdbx_seq_one_letter_code_can'))
 ptype=(poly.get('type') or '').lower()
 return {'entity_id':str(ids.get('entity_id') or ''),'description':desc,'auth_asym_ids':ids.get('auth_asym_ids') or [],'asym_ids':ids.get('asym_ids') or [],'sequence':seq,'sequence_length':len(seq) if seq else None,'polymer_type':poly.get('type'),'is_protein':('polypeptide' in ptype),'binder_like':bool(BINDER_RE.search(desc)) and not bool(EXCLUDE_RE.search(desc)),'excluded_immunoglobulin_term':bool(EXCLUDE_RE.search(desc))}

def download_pdb(pdb):
 CACHE.mkdir(parents=True,exist_ok=True);p=CACHE/f'{pdb.lower()}.pdb'
 if p.exists() and p.stat().st_size>0:return p
 url=f'https://files.rcsb.org/download/{pdb.upper()}.pdb'
 req=urllib.request.Request(url,headers={'User-Agent':'esm2-gatv2-interface-research-score-blind-audit/1.0'})
 try:
  with urllib.request.urlopen(req,timeout=60) as h:b=h.read()
 except Exception:return None
 p.write_bytes(b);return p

def parse_pdb(path):
 chains={}
 for line in path.read_text(errors='replace').splitlines():
  if not line.startswith('ATOM  ') or line[16] not in (' ','A'):continue
  aa=AA3.get(line[17:20].strip().upper())
  if not aa:continue
  ch=line[21].strip() or '_';rid=(int(line[22:26]),line[26].strip());atom=line[12:16].strip()
  if atom.startswith('H'):continue
  try:xyz=(float(line[30:38]),float(line[38:46]),float(line[46:54]))
  except Exception:continue
  r=chains.setdefault(ch,{}).setdefault(rid,{'aa':aa,'atoms':{}});r['atoms'].setdefault(atom,xyz)
 return chains

def chain_summary(c):
 ks=sorted(c);seq=''.join(c[k]['aa'] for k in ks);complete=sum(all(a in c[k]['atoms'] for a in ('N','CA','C','O')) for k in ks)
 return {'observed_residue_count':len(ks),'observed_sequence':seq,'n_ca_c_o_complete_count':complete,'all_n_ca_c_o_complete':complete==len(ks)}
def contact_count(ca, targets, cut=5.0):
 b=[v for r in ca.values() for v in r['atoms'].values()]; t=[v for c in targets for r in c.values() for v in r['atoms'].values()]
 c2=cut*cut;n=0
 for x in b:
  for y in t:
   if (x[0]-y[0])**2+(x[1]-y[1])**2+(x[2]-y[2])**2<=c2:n+=1
 return n

def main():
 if sha_file(QUERY)!=QUERY_SHA:raise ValueError('query freeze changed')
 q=json.load(open(QUERY));ids=q['returned_identifiers']
 if len(ids)!=92 or q['reported_total_count']!=92:raise ValueError('query population changed')
 OUT.mkdir(parents=True,exist_ok=True)
 metadata={};errors={}
 def one(pdb):
  try:return pdb,get_meta(pdb),None
  except Exception as e:return pdb,None,repr(e)
 with ThreadPoolExecutor(max_workers=8) as ex:
  futs=[ex.submit(one,p) for p in ids]
  for k,f in enumerate(as_completed(futs),1):
   pdb,m,e=f.result();
   if e:errors[pdb]=e
   else:metadata[pdb]=m
   if k%10==0:print(json.dumps({'metadata_done':k,'total':len(ids),'errors':len(errors)}),flush=True)

 records=[];rejections=[]
 for pdb in ids:
  pl=pdb.lower()
  if pl in PRIOR:
   rejections.append({'pdb_id':pl,'stage':'provenance','reasons':['previously_reviewed_V3_or_V4_source_record']});continue
  if pdb in errors:
   rejections.append({'pdb_id':pl,'stage':'metadata','reasons':['rcsb_metadata_fetch_failed'],'detail':errors[pdb]});continue
  entry,ents=metadata[pdb]
  release=((entry.get('rcsb_accession_info') or {}).get('initial_release_date') or '')[:10]
  methods=sorted({x.get('method') for x in entry.get('exptl',[]) if x.get('method')})
  title=(entry.get('struct') or {}).get('title') or ''
  prows=[polymer_row(e) for e in ents]; proteins=[e for e in prows if e['is_protein']]
  binders=[e for e in proteins if e['binder_like']]
  reasons=[]
  if not release or release>CUTOFF:reasons.append('released_after_cutoff_or_missing')
  if not methods:reasons.append('no_experimental_method')
  if len(proteins)<2:reasons.append('fewer_than_two_protein_polymer_entities')
  if len(binders)!=1:reasons.append(f'exactly_one_nonIg_binder_entity_required_observed_{len(binders)}')
  target_entities=[]
  if len(binders)==1:
   b=binders[0]
   if b['sequence_length'] is None or not (35<=b['sequence_length']<=200):reasons.append('binder_length_outside_35_200_or_noncanonical')
   target_entities=[e for e in proteins if e['entity_id']!=b['entity_id'] and e['sequence_length'] is not None and e['sequence_length']>=40]
   if not target_entities:reasons.append('no_nonbinder_protein_target_entity_ge40')
  if reasons:
   rejections.append({'pdb_id':pl,'stage':'metadata_filter','title':title,'release_date':release,'methods':methods,'polymer_entities':prows,'reasons':reasons});continue
  b=binders[0];p=download_pdb(pdb)
  if p is None:
   rejections.append({'pdb_id':pl,'stage':'coordinate','title':title,'reasons':['legacy_pdb_download_failed'],'binder_entity':b,'target_entities':target_entities});continue
  chains=parse_pdb(p)
  bchains=[c for c in b['auth_asym_ids'] if c in chains]
  tchain_ids=sorted({c for e in target_entities for c in e['auth_asym_ids'] if c in chains})
  if not bchains or not tchain_ids:
   rejections.append({'pdb_id':pl,'stage':'coordinate','title':title,'reasons':['binder_or_target_auth_chain_missing_in_pdb'],'binder_entity':b,'target_entities':target_entities,'parsed_chains':sorted(chains),'pdb_sha256':sha_file(p)});continue
  opts=[]
  tcoords=[chains[c] for c in tchain_ids]
  for bc in bchains:opts.append((contact_count(chains[bc],tcoords),bc))
  opts.sort(key=lambda x:(-x[0],x[1]));ncontact,bc=opts[0];bs=chain_summary(chains[bc]);reasons=[]
  if ncontact<=0:reasons.append('no_5A_contact_to_nonbinder_target_chains')
  if not bs['all_n_ca_c_o_complete']:reasons.append('selected_binder_incomplete_N_CA_C_O')
  # every target entity sequence is kept for conservative family screening; observed chain completeness is recorded but not a source rejection.
  target_rows=[]
  for e in target_entities:
   observed=[]
   for tc in e['auth_asym_ids']:
    if tc in chains:observed.append({'chain':tc,**chain_summary(chains[tc])})
   target_rows.append({**e,'observed_chains':observed})
  rec={'pdb_id':pl,'title':title,'release_date':release,'experimental_methods':methods,'entry_metadata_sha256':sha_bytes(json.dumps(entry,sort_keys=True,separators=(',',':')).encode()),'polymer_metadata_sha256':sha_bytes(json.dumps(prows,sort_keys=True,separators=(',',':')).encode()),'pdb_url':f'https://files.rcsb.org/download/{pdb.upper()}.pdb','pdb_sha256':sha_file(p),'binder_entity':b,'selected_binder_chain':bc,'selected_binder_observed':bs,'target_entities':target_rows,'all_parsed_target_chains':tchain_ids,'native_heavy_atom_pairs_le_5A_to_all_target_chains':ncontact,'status':'SOURCE_ELIGIBLE' if not reasons else 'SOURCE_REJECTED','reasons':reasons}
  if reasons:rejections.append({**rec,'stage':'coordinate_filter'})
  else:records.append(rec)

 summary={'schema_version':1,'date':'2026-10-06','status':'V5_SOURCE_INVENTORY_FROZEN_BEFORE_FAMILY_SCREEN','score_blind':True,'model_outputs_read':False,'novelty_claim':'NONE','query_freeze_sha256':QUERY_SHA,'counts':{'query_entries':len(ids),'metadata_fetch_errors':len(errors),'prior_reviewed_query_entries':sum(1 for x in ids if x.lower() in PRIOR),'source_eligible_new_records':len(records),'source_rejections':len(rejections)},'filter':{'release_cutoff':CUTOFF,'binder_description_regex':BINDER_RE.pattern,'binder_description_exclusion_regex':EXCLUDE_RE.pattern,'binder_length_min':35,'binder_length_max':200,'target_entity_min_length':40,'native_contact_cutoff_angstrom':5.0},'guardrails':['No project family result or sequence-model output used in source eligibility.','All non-binder protein target entities are retained conservatively for family screening.','Legacy PDB download failure is preserved rather than silently substituting an unverified mapping.','V4 locked clean set remains separate and no V1-V4 exclusion is reopened.']}
 (OUT/'source_inventory.json').write_text(json.dumps({'summary':summary,'records':records,'rejections':rejections},indent=2,sort_keys=True))
 print(json.dumps(summary,sort_keys=True));
 for r in records:print(r['pdb_id'],r['selected_binder_chain'],r['binder_entity']['description'],r['binder_entity']['sequence_length'],r['native_heavy_atom_pairs_le_5A_to_all_target_chains'],[e['description'] for e in r['target_entities']])
if __name__=='__main__':main()
