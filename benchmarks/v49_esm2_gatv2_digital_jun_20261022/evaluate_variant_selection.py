#!/usr/bin/env python3
"""Source-only trained partner-graph GATv2 using ESM-2 partner embeddings + V49.

EXPLORATORY study. Replaces V49 source-partner weighting, NOT the original
3D interface GATv2 adapter. Uses only source contexts to train graph attention,
and the original 12 target-context calibration measurements at inference.
No protected holdout or de novo binder generation.
"""
import argparse,copy,hashlib,json,random,sys
from pathlib import Path
import numpy as np
import torch
from torch import nn
from torch.nn import functional as F

SEED=20261022
MAX_EPOCHS=90
PATIENCE=13
HIDDEN=12
LR=.006
REG=.01
ALPHAS=(0.,.25,.5,1.)
MIN_GAIN=.004
TOP_K=(5,10,20)
torch.set_num_threads(2)

def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    return h.hexdigest()

class PartnerGATv2(nn.Module):
    def __init__(self,dim:int,nedge:int):
        super().__init__()
        self.q=nn.Linear(dim,HIDDEN,bias=False)
        self.k=nn.Linear(dim,HIDDEN,bias=False)
        self.e=nn.Linear(nedge,HIDDEN,bias=False)
        self.score=nn.Linear(HIDDEN,1,bias=False)
    def forward(self,q,k,edge,profiles):
        logits=self.score(F.leaky_relu(self.q(q)[:,None,:]+self.k(k)+self.e(edge),.2)).squeeze(-1)
        w=logits.softmax(dim=1)
        return torch.einsum('bs,bsm->bm',w,profiles)

def masked_pearson_loss(pred,truth,mask):
    den=mask.sum(dim=1,keepdim=True)
    a=(pred-(pred*mask).sum(dim=1,keepdim=True)/den)*mask
    b=(truth-(truth*mask).sum(dim=1,keepdim=True)/den)*mask
    corr=(a*b).sum(1)/torch.sqrt((a*a).sum(1)*(b*b).sum(1)+1e-8)
    return (1-corr).mean()

def edge_features(target_i,other,profiles,target_y,anchors,edit,cosdist):
    other=np.asarray(other,dtype=int)
    a=np.asarray(anchors,dtype=int)
    raw=np.mean((profiles[:,a]-target_y[a][None,:])**2,axis=1)
    cen=np.mean(((profiles[:,a]-profiles[:,a].mean(1,keepdims=True))-
                  (target_y[a]-target_y[a].mean())[None,:])**2,axis=1)
    raw= np.log1p(raw/max(float(np.median(raw)),1e-6))
    cen= np.log1p(cen/max(float(np.median(cen)),1e-6))
    e=edit[target_i,other]
    d=cosdist[target_i,other]
    ed=np.column_stack([raw,cen,e,d,raw*e,raw*d]).astype('float32')
    return ed

def packet(v49,Y,src,j,embed,edit,cosdist,policy):
    other=[s for s in src if s!=j]
    ctx=v49.build_context(Y,other)
    a=np.asarray(ctx['anchors'],dtype=int)
    ev=np.asarray(ctx['eval_idx'],dtype=int)
    ed=edge_features(j,other,Y[other],Y[j],a,edit,cosdist)
    if policy.chosen['family']=='SACT':
        base=v49.predict_sact_from_distances(policy.sact_choice,Y,Y[j],ctx,edit[j,other])
    else:
        base=v49.predict_acst(policy.acst_choice,Y,Y[j],ctx)
    mask=np.zeros(Y.shape[1],dtype='float32'); mask[ev]=1.
    return {'q':embed[j].astype('float32'),'k':embed[other].astype('float32'),
            'edge':ed,'prof':Y[other].astype('float32'),
            'truth':Y[j].astype('float32'),'base':np.asarray(base,dtype='float32'),
            'mask':mask,'ev':ev}

def pack(records):
    return [torch.from_numpy(np.stack([r[k] for r in records])) for k in
            ('q','k','edge','prof','truth','base','mask')]

def predict(v49,model,records):
    with torch.no_grad():
        q,k,e,profiles,y,base,mask=pack(records)
        P=model(q,k,e,profiles).numpy()
    B=np.stack([r['base'] for r in records])
    outcomes=np.stack([r['truth'] for r in records])
    perf={}
    for alpha in ALPHAS:
        perf[str(alpha)]=float(np.mean([
            v49.spearman((1-alpha)*B[i,r['ev']]+alpha*P[i,r['ev']],outcomes[i,r['ev']])
            for i,r in enumerate(records)]))
    return perf

def precision_at_k(predicted, actual, k):
    """Of the k predicted top candidates, how many belong to actual top k?"""
    predicted=np.asarray(predicted,dtype=float)
    actual=np.asarray(actual,dtype=float)
    assert predicted.shape==actual.shape and len(actual)>k
    assert np.isfinite(predicted).all() and np.isfinite(actual).all()
    chosen=set(np.argsort(-predicted,kind='mergesort')[:k])
    best=set(np.argsort(-actual,kind='mergesort')[:k])
    return float(len(chosen & best)/k)


def run(args):
    global SEED
    SEED=args.seed
    root=args.repo.resolve()
    bench=root/'benchmarks/v49_external_plm_20261021'
    sys.path[:0]=[str(root/'src'),str(bench)]
    from compare_v49_jun import public_loader,bootstrap_diff,DATA_SHA,PARTNER_SHA
    import v49_ra_sact_reference as v49
    partners=root/'audit_sources/v49/jun_partners.tsv'
    assert sha(args.workbook)==DATA_SHA and sha(partners)==PARTNER_SHA
    seqs,wt,targets,keys,y,nall=public_loader(root)(args.workbook,partners)
    Y=y.T.astype(float);assert Y.shape==(52,294)
    em=np.load(args.embeddings)
    mapemb={str(n):np.asarray(x) for n,x in zip(em['names'],em['vectors'])}
    emb=np.stack([mapemb[t] for t in targets]).astype('float32')
    # Mean-centering on outer sources only. Both target and source sequences allowed.
    edit=v49.sequence_distance_matrix([seqs[t] for t in targets])
    scores={k:np.full(52,np.nan) for k in ('V49','TRAIN_SELECTED','GRAPH_ONLY')}
    replay=json.loads((bench/'jun_frozen_5000.json').read_text())
    topk={name:{str(k):np.full(52,np.nan) for k in TOP_K} for name in ('V49','TRAIN_SELECTED','GRAPH_ONLY')}
    example_rankings=[]
    fold_details={}
    for fold in range(6):
        torch.manual_seed(SEED+fold);random.seed(SEED+fold)
        rng=np.random.default_rng(SEED+fold)
        src=[j for j in range(52) if j%6!=fold]
        held=[j for j in range(52) if j%6==fold]
        policy=v49.fit_source_policy(Y[src],[seqs[targets[j]] for j in src],
                      gate_seed=20261010+fold,gate_permutations=5000)
        assert list(policy.anchors)==replay['folds'][str(fold)]['anchors']
        assert policy.chosen['family']==replay['folds'][str(fold)]['selected']['family']
        centered=emb-emb[src].mean(0)
        unit=centered/np.maximum(np.linalg.norm(centered,axis=1,keepdims=True),1e-10)
        cosine=np.maximum(1-unit@unit.T,0.)
        centered=centered/np.maximum(np.std(centered[src]),1e-5)
        records=[packet(v49,Y,src,j,centered,edit,cosine,policy) for j in src]
        perm=rng.permutation(len(records))
        valcount=max(8,len(records)//4)
        train=[records[int(z)] for z in perm[valcount:]]
        valid=[records[int(z)] for z in perm[:valcount]]
        train_q,train_k,train_e,train_p,train_y,train_b,train_mask=pack(train)
        valid_q,valid_k,valid_e,valid_p,valid_y,valid_b,valid_mask=pack(valid)
        G=PartnerGATv2(centered.shape[1],6)
        optimizer=torch.optim.AdamW(G.parameters(),lr=LR,weight_decay=REG)
        best=float('inf');state=None;stop=0;best_epoch=None
        for epoch in range(MAX_EPOCHS):
            G.train();optimizer.zero_grad()
            p=G(train_q,train_k,train_e,train_p)
            loss=masked_pearson_loss(p,train_y,train_mask)
            loss.backward();optimizer.step()
            G.eval()
            with torch.no_grad():
                v=G(valid_q,valid_k,valid_e,valid_p)
                vl=float(masked_pearson_loss(v,valid_y,valid_mask))
            if vl<best-1e-5:
                best=vl;state=copy.deepcopy(G.state_dict());stop=0;best_epoch=epoch
            else:
                stop+=1
                if stop>=PATIENCE: break
        G.load_state_dict(state);G.eval()
        perf=predict(v49,G,valid)
        chosen=max(ALPHAS,key=lambda a:(perf[str(a)],-ALPHAS.index(a)))
        if perf[str(chosen)]<perf['0.0']+MIN_GAIN:chosen=0.0
        for j in held:
            a=np.asarray(policy.anchors,dtype=int)
            eval_idx=np.asarray(policy.eval_indices,dtype=int)
            base=v49.predict_unseen_target(policy,Y[src],seqs[targets[j]],Y[j,a])
            s=v49.spearman(base[eval_idx],Y[j,eval_idx])
            assert abs(s-float(replay['scores']['RA_SACT']['per_context'][targets[j]]))<1e-10
            calibrated_vector=v49.target_vector_from_calibration(Y.shape[1],a,Y[j,a])
            e=edge_features(j,src,Y[src],calibrated_vector,a,edit,cosine)
            with torch.no_grad():
                inp=(torch.from_numpy(centered[j][None,:].astype('float32')),
                    torch.from_numpy(centered[src][None,:,:].astype('float32')),
                    torch.from_numpy(e[None,:,:]),
                    torch.from_numpy(Y[src][None,:,:].astype('float32')))
                graphpred=G(*inp)[0].numpy()
            scores['V49'][j]=s
            scores['GRAPH_ONLY'][j]=v49.spearman(graphpred[eval_idx],Y[j,eval_idx])
            combined=(1-chosen)*base+chosen*graphpred
            scores['TRAIN_SELECTED'][j]=v49.spearman(combined[eval_idx],Y[j,eval_idx])
            test_obs=Y[j,eval_idx]
            candidate_predictions={'V49':base[eval_idx],
                                   'TRAIN_SELECTED':combined[eval_idx],
                                   'GRAPH_ONLY':graphpred[eval_idx]}
            for name,pred in candidate_predictions.items():
                for k in TOP_K:
                    topk[name][str(k)][j]=precision_at_k(pred,test_obs,k)
            # Examples are retrospective ranked variants, NOT proposed new de novo binders.
            if j in (0,1,2):
                rank_idx=np.argsort(-combined[eval_idx],kind='mergesort')[:10]
                example_rankings.append({
                    'partner':targets[j],
                    'top_ten_by_combined_prediction':[
                        ''.join((str(keys[int(eval_idx[ii])][1]),str(keys[int(eval_idx[ii])][0]),str(keys[int(eval_idx[ii])][2])))
                        for ii in rank_idx
                    ],
                    'labels_not_used_for_ranking':True
                })
        fold_details[str(fold)]={'n_source':len(src),'n_neural_train':len(train),'n_neural_val':len(valid),
                                 'best_epoch':best_epoch,'val_spearman_by_alpha':perf,
                                 'chosen_alpha':chosen,
                                 'heldout_contexts':[targets[j] for j in held]}
        print('fold',fold,'chosen',chosen,'source val',perf,
              'heldout_delta',float((scores['TRAIN_SELECTED'][held]-scores['V49'][held]).mean()),flush=True)
    ref=scores['V49']
    result={'status':'PARTNER_GRAPH_GATV2_ESM2_V49_EXPLORATORY_COMPLETE',
      'scope':'Source-context graph attention using ESM2 partner embeddings and V49 calibration. No 3D interface graphs; no de novo binder generation.',
      'method':'Neural GATv2 learns source-partner weights from source contexts; validation on disjoint outer-source contexts chooses convex blend with unchanged V49; target mutation outcomes withheld until scoring.',
      'gate':{'min_source_validation_gain':MIN_GAIN,'blend_alphas':ALPHAS},
      'hyperparameters':{'max_epochs':MAX_EPOCHS,'patience':PATIENCE,'hidden':HIDDEN,'lr':LR,'weight_decay':REG},
      'data':{'52_contexts':True,'mutations':294,'calibration':12,'evaluation':282},
      'metrics':{k:{'macro_spearman':float(a.mean()), **({} if k=='V49' else {'difference_vs_V49':bootstrap_diff(a,ref,seed=SEED,repeats=10000)})} for k,a in scores.items()},
      'folds':fold_details,'frozen_v49_changed':False,'original_final_holdout_opened':False,
      'variant_selection':{
          'definition':'Among the top k predicted unmeasured variants, fraction also in top k by held-out measured response; NOT physical stability or de novo design success',
          'random_baseline_expected_precision':{str(k):float(k/282) for k in TOP_K},
          'by_model':{
              name:{
                  str(k):{
                      'mean_precision_at_k':float(arr.mean()),
                      **({} if name=='V49' else {
                          'delta_vs_v49':bootstrap_diff(arr,topk['V49'][str(k)],seed=SEED,repeats=10000)})
                  } for k,arr in d.items()
              } for name,d in topk.items()
          },
          'retrospective_examples':example_rankings
      },
      'posthoc_exploratory':True}
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(json.dumps(result['metrics'],indent=2),flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--repo',type=Path,required=True)
    ap.add_argument('--workbook',type=Path,required=True)
    ap.add_argument('--embeddings',type=Path,required=True)
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--seed',type=int,default=20261022)
    run(ap.parse_args())
