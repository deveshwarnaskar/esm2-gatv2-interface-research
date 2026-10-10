#!/usr/bin/env python3
import csv,gzip,math,json,sys
from collections import Counter,defaultdict
p=sys.argv[1]
def fnum(x):
    try:
        v=float(x); return v if math.isfinite(v) else None
    except: return None
rows=[]
with gzip.open(p,'rt',encoding='utf-8-sig',newline='') as f:
    for r in csv.DictReader(f,delimiter='\t'):
        nmut=int(r.get('Nmut_bait') or 0)
        if nmut!=1: continue
        mut=(r.get('mut_aa_bait') or '').strip(); wt=(r.get('wt_aa_bait') or '').strip()
        if len(mut)!=1 or len(wt)!=1 or mut=='*' or wt=='*': continue
        y=fnum(r.get('logFC')); gp=fnum(r.get('global_model_pred')); ip=fnum(r.get('ind_model_pred')); spe=fnum(r.get('ddG_spe'))
        partner=(r.get('wt_prey') or '').strip(); bait=(r.get('wt_bait') or '').strip(); pos=(r.get('pos_bait') or '').strip()
        if y is None or not partner or not bait or not pos: continue
        rows.append((bait,pos,wt,mut,partner,y,gp,ip,spe))
print('single_valid',len(rows))
print('baits',len(set(x[0] for x in rows)),'partners',len(set(x[4] for x in rows)),'mutations',len(set(x[:4] for x in rows)))
for name,idx in [('global',6),('ind',7),('spe',8)]:
    rr=[x for x in rows if x[idx] is not None]
    print(name,'finite',len(rr),'mutations',len(set(x[:4] for x in rr)),'partners',len(set(x[4] for x in rr)))
    grp=defaultdict(set)
    for x in rr: grp[x[:4]].add(x[4])
    multi=[k for k,v in grp.items() if len(v)>=2]
    print(name,'multi_partner_mutations',len(multi),'contexts',sum(len(grp[k]) for k in multi))
# complete mutation panels with measured logFC + predictor
for name,idx in [('global',6),('ind',7),('spe',8)]:
    grp=defaultdict(list)
    for x in rows:
        if x[idx] is not None: grp[x[:4]].append(x)
    hist=Counter(len({z[4] for z in v}) for v in grp.values())
    print(name,'panel_hist_top',sorted(hist.items())[-10:])
