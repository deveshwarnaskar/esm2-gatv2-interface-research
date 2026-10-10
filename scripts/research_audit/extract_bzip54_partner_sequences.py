#!/usr/bin/env python3
import csv,gzip,json,sys
p=sys.argv[1]; out=sys.argv[2]
seqs={}
with gzip.open(p,'rt',encoding='utf-8-sig',newline='') as f:
    for n,r in enumerate(csv.DictReader(f,delimiter='\t'),1):
        k=(r.get('wt_prey') or '').strip(); s=(r.get('finalPreyAA') or '').strip().rstrip('*')
        if k and s: seqs.setdefault(k,s)
        if len(seqs)>=54: break
print('rows_scanned',n,'partners',len(seqs),'lengths',sorted(set(map(len,seqs.values()))))
open(out,'w').write(json.dumps(dict(sorted(seqs.items())),indent=2)+'\n')
