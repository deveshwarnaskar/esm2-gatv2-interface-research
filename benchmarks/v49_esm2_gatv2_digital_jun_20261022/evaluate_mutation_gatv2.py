#!/usr/bin/env python3
"""Source-trained GATv2 mutation-graph residual for frozen V49 + pretrained ESM-2.

EXPLORATORY: This graph has mutation nodes and feature-similarity edges;
it is NOT the legacy PINDER target-binder interface graph. It does not test
de novo sequence design or real binding affinity.

For each frozen JUN outer fold: fit V49 only on source contexts, form
source-only leave-one-source-out pseudo-targets, train GATv2 attention to
propagate calibration residuals through mutation-feature edges, and select
a correction strength from training/source pseudo-target validation.
True outer target evaluation outcomes are read only after full prediction.
"""
from __future__ import annotations
import argparse, copy, csv, hashlib, json, random, sys
from pathlib import Path
import numpy as np
import torch
from torch import nn
from torch.nn import functional as F

# Fixed exploratory experiment hyperparameters, not selected on outer target outcomes.
SEED=20261022
LAMBDA_CHOICES=(0.0,0.25,0.5,1.0)
EPOCHS=55
PATIENCE=10
HIDDEN=16
LR=0.012
WEIGHT_DECAY=0.003
torch.set_num_threads(2)

class MutationGATv2(nn.Module):
    """Single-head GATv2: query-mutant -> measured anchor-mutant graph.

    Attention order is q(x_i) + k(x_a) + e(pair_{i,a}) before LeakyReLU
    and scalar projection, unlike standard GAT's static preactivation score.
    Values are the anchor residuals from experimentally/calculator-scored data.
    """
    def __init__(self,nfeat:int,nedge:int,hidden:int=HIDDEN):
        super().__init__()
        self.q=nn.Linear(nfeat,hidden,bias=False)
        self.k=nn.Linear(nfeat,hidden,bias=False)
        self.e=nn.Linear(nedge,hidden,bias=False)
        self.score=nn.Linear(hidden,1,bias=False)
        self.gate=nn.Parameter(torch.tensor(0.1))

    def forward(self,xq,xa,edges,anchor_residual):
        # xq [M,F], xa [B,A,F], edges [B,M,A,E], residual [B,A]
        joint=(self.q(xq)[None,:,None,:]+
               self.k(xa)[:,None,:,:]+self.e(edges))
        logits=self.score(F.leaky_relu(joint,negative_slope=.2)).squeeze(-1)
        attention=logits.softmax(dim=-1)
        interpolated=(attention * anchor_residual[:,None,:]).sum(dim=-1)
        return torch.tanh(self.gate)*interpolated

def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as fh:
        for b in iter(lambda:fh.read(1<<20),b''):h.update(b)
    return h.hexdigest()

def features(keys,z8,z150):
    pos=np.asarray([int(k[0]) for k in keys],dtype=int)
    wt=np.asarray([str(k[1]) for k in keys],dtype=str)
    mut=np.asarray([str(k[2]) for k in keys],dtype=str)
    alph='ACDEFGHIKLMNPQRSTVWY'
    idx={c:i for i,c in enumerate(alph)}
    P=np.zeros((len(keys),20),dtype=np.float32)
    W=np.zeros_like(P)
    for i,(w,m) in enumerate(zip(wt,mut)):
        P[i,idx[m]]=1
        W[i,idx[w]]=1
    z8=(z8-z8.mean())/max(z8.std(),1e-9)
    z150=(z150-z150.mean())/max(z150.std(),1e-9)
    # ESM-2 8M & 150M scores; physical-residue identity and position.
    X=np.column_stack([z8,z150,(pos-pos.min())/max(1,pos.max()-pos.min()),
                       P,W]).astype('float32')
    # Edge features derive ONLY from mutation identities and pretrained LM scores.
    diff=np.abs(pos[:,None]-pos[None,:]).astype('float32')
    samepos=(diff==0).astype('float32')
    same_mut=(mut[:,None]==mut[None,:]).astype('float32')
    same_wt=(wt[:,None]==wt[None,:]).astype('float32')
    e=np.stack([diff/max(float(diff.max()),1),samepos,same_mut,same_wt,
             np.abs(z8[:,None]-z8[None,:])/4,
             np.abs(z150[:,None]-z150[None,:])/4,
             (z8[:,None]*z8[None,:])/4,
             (z150[:,None]*z150[None,:])/4],axis=-1).astype('float32')
    return X,e

def get_source_pseudo(model,Y,src,seqs,targets,policy):
    """LOO target profile and model prediction are constructed with source labels only."""
    data=[]
    for jj in src:
        rest=[k for k in src if k!=jj]
        ctx=model.build_context(Y,rest)
        if policy.chosen['family']=='SACT':
            d=np.asarray([model.normalized_sequence_distance(seqs[targets[jj]],seqs[targets[k]]) for k in rest])
            base=model.predict_sact_from_distances(policy.sact_choice,Y,Y[jj],ctx,d)
        else:
            base=model.predict_acst(policy.acst_choice,Y,Y[jj],ctx)
        # Source-only pseudo target anchors and true residual for the rest of variants.
        a=np.asarray(ctx['anchors'],dtype=int)
        ev=np.asarray(ctx['eval_idx'],dtype=int)
        r=np.asarray(Y[jj]-base,dtype='float32')
        data.append({'index':jj,'anchors':a,'eval':ev,'residual':r,'base':base})
    return data

def pack(data,X,edges,scale):
    XA=np.stack([X[d['anchors']] for d in data])
    EA=np.stack([edges[:,d['anchors'],:] for d in data])
    AR=np.stack([d['residual'][d['anchors']] for d in data])/scale
    R=np.stack([d['residual'] for d in data])/scale
    MASK=np.stack([np.isin(np.arange(len(X)),d['eval']).astype('float32') for d in data])
    return (torch.from_numpy(XA.astype('float32')),
            torch.from_numpy(EA.astype('float32')),
            torch.from_numpy(AR.astype('float32')),
            torch.from_numpy(R.astype('float32')),
            torch.from_numpy(MASK.astype('float32')))

def source_eval_spearman(source_data,preds,lam,model):
    scores=[]
    for t,d in enumerate(source_data):
        ev=d['eval']
        scores.append(model.spearman(d['base'][ev]+lam*preds[t,ev],
                                     d['base'][ev]+d['residual'][ev]))
    return float(np.mean(scores))

def run(args):
    repo=args.repo.resolve()
    bench=repo/'benchmarks/v49_external_plm_20261021'
    sys.path[:0]=[str(repo/'src'),str(bench)]
    import v49_ra_sact_reference as v49
    from compare_v49_jun import public_loader,external_scores,bootstrap_diff,DATA_SHA,PARTNER_SHA
    partner=repo/'audit_sources/v49/jun_partners.tsv'
    assert sha(args.workbook)==DATA_SHA and sha(partner)==PARTNER_SHA
    replay=json.loads((bench/'jun_frozen_5000.json').read_text())
    assert replay['scientific_mode']=='FROZEN'
    seqs,wt,targets,keys,y,nall=public_loader(repo)(args.workbook,partner)
    Y=y.T.astype('float64')
    assert Y.shape==(52,294)
    z8=external_scores(bench/'esm2_8m/esm2-8m_zero_shot.csv',keys)
    z150=external_scores(bench/'esm2-150m/esm2-150m_zero_shot.csv',keys)
    x,edge=features(keys,z8,z150)
    xq=torch.from_numpy(x)

    all_base=np.full(52,np.nan)
    all_attention=np.full(52,np.nan)
    all_raw=np.full(52,np.nan)
    folds={}
    for fold in range(6):
        random.seed(SEED+fold);np.random.seed(SEED+fold);torch.manual_seed(SEED+fold)
        held=[i for i in range(52) if i%6==fold]
        src=[i for i in range(52) if i%6!=fold]
        policy=v49.fit_source_policy(Y[src],[seqs[targets[j]] for j in src],
                                     gate_seed=20261010+fold,gate_permutations=5000)
        assert list(policy.anchors)==replay['folds'][str(fold)]['anchors']
        assert policy.chosen['family']==replay['folds'][str(fold)]['selected']['family']
        pseudo=get_source_pseudo(v49,Y,src,seqs,targets,policy)
        # Source-only 75/25 split; no outer held-out target can enter training.
        rng=np.random.default_rng(SEED+fold)
        perm=rng.permutation(len(pseudo))
        valn=max(6,round(len(pseudo)*.25))
        train=[pseudo[i] for i in perm[valn:]]
        valid=[pseudo[i] for i in perm[:valn]]
        # Source-only response scale (never inferred from held target).
        scale=max(float(np.std(np.concatenate([d['residual'][d['eval']] for d in train]))),1e-6)
        xa,ea,ar,r,mask=pack(train,x,edge,scale)
        vx,ve,vr,vy,vm=pack(valid,x,edge,scale)
        neural=MutationGATv2(x.shape[1],edge.shape[-1])
        optim=torch.optim.AdamW(neural.parameters(),lr=LR,weight_decay=WEIGHT_DECAY)
        best_val=float('inf'); best_params=None;wait=0; best_epoch=-1
        for epoch in range(EPOCHS):
            neural.train()
            optim.zero_grad()
            pred=neural(xq,xa,ea,ar)
            # On training sources, available mutation labels are accessible; mask pseudo-target anchors.
            loss=(((pred-r)*mask)**2).sum()/mask.sum()
            loss.backward()
            optim.step()
            neural.eval()
            with torch.no_grad():
                vpred=neural(xq,vx,ve,vr)
                vl=float(((((vpred-vy)*vm)**2).sum()/vm.sum()).item())
            if vl<best_val-1e-6:
                best_val=vl;best_params=copy.deepcopy(neural.state_dict())
                best_epoch=epoch;wait=0
            else:
                wait+=1
                if wait>=PATIENCE:break
        neural.load_state_dict(best_params); neural.eval()
        with torch.no_grad():
            vpred=(neural(xq,vx,ve,vr).numpy()*scale)
        inner={str(lam):source_eval_spearman(valid,vpred,lam,v49) for lam in LAMBDA_CHOICES}
        chosen=max(LAMBDA_CHOICES,key=lambda q:(inner[str(q)],-LAMBDA_CHOICES.index(q)))
        anchor=np.asarray(policy.anchors,dtype=int)
        ev=np.asarray(policy.eval_indices,dtype=int)
        trainbase=Y[src]
        for jj in held:
            cal=Y[jj,anchor]
            base=v49.predict_unseen_target(policy,trainbase,seqs[targets[jj]],cal)
            score=v49.spearman(base[ev],Y[jj,ev])
            ref=float(replay['scores']['RA_SACT']['per_context'][targets[jj]])
            assert abs(score-ref)<1e-10,('V49 mismatch',targets[jj])
            resid=(cal-base[anchor]).astype('float32')
            with torch.no_grad():
                xa_t=torch.from_numpy(x[anchor][None,:,:])
                ea_t=torch.from_numpy(edge[:,anchor,:][None,:,:,:])
                ra_t=torch.from_numpy(resid[None,:]/scale)
                correction=neural(xq,xa_t,ea_t,ra_t)[0].numpy()*scale
            all_base[jj]=score
            all_raw[jj]=v49.spearman(base[ev]+correction[ev],Y[jj,ev])
            all_attention[jj]=v49.spearman(base[ev]+chosen*correction[ev],Y[jj,ev])
        folds[str(fold)]={
            'n_source':len(src),'n_inner_train':len(train),'n_inner_val':len(valid),
            'best_epoch':best_epoch,'inner_val_mse_normalized':best_val,
            'source_val_macro_spearman_by_scale':inner,
            'selected_scale':chosen,
            'gatv2_gate_after_training':float(neural.gate.item()),
            'heldout_contexts':[targets[j] for j in held]
        }
        print('outer fold',fold,'source-val scales',inner,'chosen',chosen,
              'heldout diff',float((all_attention[held]-all_base[held]).mean()),flush=True)
    assert np.all(np.isfinite(all_attention))
    result={
        'status':'DIGITAL_JUN_MUTATION_GRAPH_GATV2_EVALUATED',
        'scope':'Exploratory cross-context mutation-response ranking, NOT de novo design, NOT original 3D target-binder adapter',
        'components':{'V49':'frozen source-only policy','ESM2':'pretrained 8M/150M mutation scores',
                      'GATv2':'NEW trainable 1-head attention on mutation similarity graph; target residuals attached only at anchor nodes'},
        'input_caveat':'No matched target-binder 3D structures in this JUN benchmark; no structural interface edges',
        'data':{'workbook_sha256':sha(args.workbook),'contexts':52,'matched_mutations':294,'target_anchor_labels':12,'target_evaluation_mutations':282},
        'hyperparameters':{'epochs_max':EPOCHS,'patience':PATIENCE,'hidden_dim':HIDDEN,'lr':LR,
                           'weight_decay':WEIGHT_DECAY,'gate_permutations':5000,'source_only_strength_choices':LAMBDA_CHOICES},
        'metrics':{
          'V49':{'macro_spearman':float(all_base.mean())},
          'V49_PLUS_GATV2_ESM2_SOURCE_SELECTED':{
             'macro_spearman':float(all_attention.mean()),
             'delta':bootstrap_diff(all_attention,all_base,seed=20261022,repeats=10000)},
          'V49_PLUS_GATV2_ESM2_RAW_NO_SELECTION':{
             'macro_spearman':float(all_raw.mean()),
             'delta':bootstrap_diff(all_raw,all_base,seed=20261022,repeats=10000)}
        },
        'folds':folds,'protected_original_holdout_opened':False,'frozen_v49_modified':False,
        'training_label_access':'Source context labels only; each outer heldout context supplies 12 anchor measurements and 282 evaluation responses are never used for fit/selection',
        'posthoc_exploratory':True
    }
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(json.dumps(result['metrics'],indent=2),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--repo',type=Path,required=True)
    p.add_argument('--workbook',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    run(p.parse_args())
