#!/usr/bin/env python3
import json,sys,hashlib
seqs=json.load(open(sys.argv[1])); names=sorted(seqs)
def lev(a,b):
    prev=list(range(len(b)+1))
    for i,x in enumerate(a,1):
        cur=[i]
        for j,y in enumerate(b,1): cur.append(min(cur[-1]+1,prev[j]+1,prev[j-1]+(x!=y)))
        prev=cur
    return prev[-1]
def dist(a,b): return lev(seqs[a],seqs[b])/max(len(seqs[a]),len(seqs[b]))
D={(a,b):dist(a,b) for i,a in enumerate(names) for b in names[i+1:]}
def d(a,b):
    if a==b: return 0.0
    return D[(a,b)] if (a,b) in D else D[(b,a)]
pairs=sorted(((d(a,b),a,b) for i,a in enumerate(names) for b in names[i+1:]), key=lambda x:(-x[0],x[1],x[2]))
med=[pairs[0][1],pairs[0][2]]
while len(med)<6:
    cand=sorted(((min(d(n,m) for m in med),n) for n in names if n not in med), key=lambda x:(-x[0],x[1]))
    med.append(cand[0][1])
clusters={m:[] for m in med}
for n in names:
    m=min(med,key=lambda x:(d(n,x),x)); clusters[m].append(n)
folds=[{'fold':i,'medoid':m,'partners':sorted(clusters[m])} for i,m in enumerate(med)]
out={'schema_version':1,'method':'6-way deterministic farthest-medoid clustering by normalized Levenshtein distance; sequence only; no assay outcomes','medoids':med,'folds':folds}
json.dump(out,open(sys.argv[2],'w'),indent=2,sort_keys=True); open(sys.argv[2],'a').write('\n')
print('medoids',med); print('sizes',[len(x['partners']) for x in folds]); print('sha256',hashlib.sha256(open(sys.argv[2],'rb').read()).hexdigest())
