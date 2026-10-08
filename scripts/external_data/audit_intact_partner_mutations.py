#!/usr/bin/env python3
from __future__ import annotations
import argparse, csv, hashlib, json, re
from collections import Counter, defaultdict
from pathlib import Path
AA20=set('ACDEFGHIKLMNPQRSTVWY')

def sha256(path:Path)->str:
 h=hashlib.sha256()
 with path.open('rb') as f:
  for b in iter(lambda:f.read(1<<20),b''): h.update(b)
 return h.hexdigest()

def parse_effect(feature_type:str):
 s=feature_type.lower()
 if 'increas' in s: return 'increase'
 if 'decreas' in s or 'disrupt' in s: return 'decrease'
 return None

def protein_participants(text:str):
 out=[]
 for tok in text.split('|'):
  ident=tok.strip().split('(')[0].strip()
  if ident.startswith(('uniprotkb:','ensembl:')): out.append(ident)
 return sorted(set(out))

def main():
 ap=argparse.ArgumentParser()
 ap.add_argument('--input',required=True)
 ap.add_argument('--outdir',required=True)
 a=ap.parse_args(); src=Path(a.input); out=Path(a.outdir); out.mkdir(parents=True,exist_ok=True)
 counts=Counter(); subctx=defaultdict(lambda:defaultdict(list)); bypub=defaultdict(lambda:defaultdict(lambda:defaultdict(set)))
 with src.open(encoding='utf-8') as f:
  r=csv.DictReader(f,delimiter='\t')
  for row in r:
   counts['rows']+=1; g=lambda k:(row.get(k) or '').strip(); eff=parse_effect(g('Feature type'))
   if not eff: continue
   counts['effect_rows']+=1
   wt,mut,rng,ac=g('Original sequence'),g('Resulting sequence'),g('Feature range(s)'),g('Affected protein AC')
   if not(len(wt)==1 and len(mut)==1 and wt in AA20 and mut in AA20): continue
   m=re.fullmatch(r'(\d+)-(\d+)',rng)
   if not m or m.group(1)!=m.group(2) or not ac: continue
   counts['single_aa_effect_rows']+=1; pos=int(m.group(1)); parts=protein_participants(g('Interaction participants'))
   if len(parts)!=2: continue
   core=ac.split(':',1)[-1]; affected=next((x for x in parts if x==ac or x.split(':',1)[-1]==core),None)
   if affected is None: continue
   partner=parts[0] if parts[1]==affected else parts[1]
   if partner==affected: continue
   counts['clean_binary_single_effect_rows']+=1; key=(affected,pos,wt,mut); pmid=g('PubMedID') or '__NO_PMID__'
   rec={'effect':eff,'feature_type':g('Feature type'),'pubmed':pmid,'interaction_ac':g('Interaction AC'),'feature_ac':g('Feature AC'),'partner':partner}
   subctx[key][partner].append(rec); bypub[key][pmid][partner].add(eff)
 multi={k:v for k,v in subctx.items() if len(v)>=2}; opposite={}
 for k,v in multi.items():
  pe={p:{x['effect'] for x in xs} for p,xs in v.items()}; inc=[p for p,e in pe.items() if e=={'increase'}]; dec=[p for p,e in pe.items() if e=={'decrease'}]
  if inc and dec: opposite[k]={'increase':inc,'decrease':dec}
 samepub=[]
 for k,pubs in bypub.items():
  for pmid,partners in pubs.items():
   inc=[p for p,e in partners.items() if e=={'increase'}]; dec=[p for p,e in partners.items() if e=={'decrease'}]
   if inc and dec: samepub.append((k,pmid,inc,dec,partners))
 summary={'schema_version':1,'source_url':'https://ftp.ebi.ac.uk/pub/databases/intact/current/various/mutations.tsv','source_sha256':sha256(src),'counts':dict(counts),'unique_clean_binary_substitutions':len(subctx),'same_substitution_multiple_partners':len(multi),'mutated_proteins_with_multi_partner_substitutions':len({k[0] for k in multi}),'same_substitution_opposite_effect_across_partners':len(opposite),'mutated_proteins_with_opposite_partner_effects':len({k[0] for k in opposite}),'same_mutation_same_publication_opposite_partner_effect_cases':len(samepub),'same_publication_unique_mutations':len({x[0] for x in samepub}),'same_publication_mutated_proteins':len({x[0][0] for x in samepub}),'same_publication_publications':len({x[1] for x in samepub if x[1]!='__NO_PMID__'}),'same_publication_partner_contexts':sum(len(x[4]) for x in samepub),'max_distinct_partners_for_one_substitution':max((len(v) for v in multi.values()),default=0),'decision':'PUBLIC_SIGNAL_EXISTS_BUT_NOT_ARCHITECTURE_AUTHORIZATION','novelty_claim':'NONE'}
 (out/'summary.json').write_text(json.dumps(summary,indent=2,sort_keys=True)+'\n')
 detail={'schema_version':1,'summary':{k:v for k,v in summary.items() if k not in {'counts'}},'top_publications':Counter(x[1] for x in samepub).most_common(100),'examples':[]}
 for k,pmid,inc,dec,partners in sorted(samepub,key=lambda x:(-len(x[4]),x[0]))[:250]:
  detail['examples'].append({'protein':k[0],'position':k[1],'wt':k[2],'mut':k[3],'pmid':pmid,'partner_count':len(partners),'increase_partners':inc,'decrease_partners':dec})
 (out/'same_publication_opposite_effect.json').write_text(json.dumps(detail,indent=2,sort_keys=True)+'\n')
 print(json.dumps(summary,sort_keys=True))
if __name__=='__main__': main()
