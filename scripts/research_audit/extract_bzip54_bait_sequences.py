#!/usr/bin/env python3
import csv,gzip,json,sys
p,out=sys.argv[1:3]; seqs={}
with gzip.open(p,'rt',encoding='utf-8-sig',newline='') as f:
 for n,r in enumerate(csv.DictReader(f,delimiter='\t'),1):
  try: nm=int(r.get('Nmut_bait') or -1)
  except: continue
  if nm!=0: continue
  k=(r.get('wt_bait') or '').strip(); s=(r.get('finalBaitAA') or '').strip().rstrip('*')
  if k and s: seqs.setdefault(k,s)
  if len(seqs)>=54: break
print('rows_scanned',n,'baits',len(seqs),'lengths',sorted(set(map(len,seqs.values()))))
open(out,'w').write(json.dumps(dict(sorted(seqs.items())),indent=2)+'\n')
