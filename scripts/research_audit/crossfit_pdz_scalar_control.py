"""Exploratory held-position scalar abundance diagnostic, not a design model."""
import hashlib
import json
import numpy as np
from inspect_pdz_release import ROOT
from audit_pdz_matched_quality import COHORTS, load_sources, reference, prepare, pearson, spearman


def main():
    tables, hashes = load_sources()
    report = {'schema_version':1,'novelty_claim':'NONE',
              'scope':'exploratory five-fold held-residue-position scalar diagnostic after descriptive exposure',
              'original_validation_or_final_holdout_used':False,
              'sequence_or_structure_design_model_trained':False,
              'held_out_abundance_is_oracle_diagnostic_input':True,
              'source_sha256':hashes,'seed':20261008,'folds':5,
              'coarse_binder_family_count':1,'blocks':[]}
    for domain,targets in COHORTS.items():
        wt = reference(tables[domain])
        if any(reference(tables[t])!=wt for t in targets):
            raise ValueError('Protein reference changed across target contexts')
        prepared = [prepare(tables[lib],wt)[0] for lib in (domain,)+targets]
        matched = set(prepared[0])&set(prepared[1])&set(prepared[2])
        for block in sorted({k[0] for k in matched}):
            keys = sorted(k for k in matched if k[0]==block)
            positions = np.asarray([prepared[0][k]['position'] for k in keys])
            unique = np.unique(positions)
            base = {'domain':domain,'block':block,'rows':len(keys),'residue_positions':len(unique)}
            if len(unique)<5:
                report['blocks'].append({**base,'eligible':False,'reason':'fewer than five residue-position groups'})
                continue
            q = np.asarray([prepared[0][k]['value'] for k in keys])
            y = np.asarray([prepared[1][k]['value']-prepared[2][k]['value'] for k in keys])
            shuffled = unique.copy()
            np.random.default_rng(20261008).shuffle(shuffled)
            position_fold = {int(p):i%5 for i,p in enumerate(shuffled)}
            row_fold = np.asarray([position_fold[int(p)] for p in positions])
            pred_constant, pred_q = np.empty(len(keys)),np.empty(len(keys))
            fold_counts = []
            for fold in range(5):
                train,test = row_fold!=fold,row_fold==fold
                if set(positions[train])&set(positions[test]):
                    raise ValueError('Residue positions leaked across folds')
                pred_constant[test] = y[train].mean()
                x_train = np.column_stack([np.ones(train.sum()),q[train]])
                x_test = np.column_stack([np.ones(test.sum()),q[test]])
                coefficients,_,rank,_ = np.linalg.lstsq(x_train,y[train],rcond=None)
                if rank!=2:
                    raise ValueError('Abundance regression rank deficient')
                pred_q[test] = x_test@coefficients
                fold_counts.append({'fold':fold,'train_rows':int(train.sum()),'test_rows':int(test.sum()),
                                    'test_positions':int(len(set(positions[test])))})
            constant_mse = float(np.mean((y-pred_constant)**2))
            quality_mse = float(np.mean((y-pred_q)**2))
            residual = y-pred_q
            report['blocks'].append({**base,'eligible':True,'fold_counts':fold_counts,
                'position_fold_sha256':hashlib.sha256(json.dumps(position_fold,sort_keys=True).encode()).hexdigest(),
                'intercept_only':{'oof_mse':constant_mse,'oof_pearson':pearson(pred_constant,y),
                                  'oof_spearman':spearman(pred_constant,y)},
                'abundance_regression':{'oof_mse':quality_mse,'oof_pearson':pearson(pred_q,y),
                                        'oof_spearman':spearman(pred_q,y)},
                'relative_mse_reduction':1-quality_mse/constant_mse if constant_mse>0 else None,
                'raw_difference_versus_abundance':{'pearson':pearson(y,q),'spearman':spearman(y,q)},
                'oof_residual_versus_abundance':{'pearson':pearson(residual,q),'spearman':spearman(residual,q)}})
    report['caveats'] = ['exploratory; descriptive data were already inspected',
                         'one binder family; position transfer is not family transfer',
                         'quality is experimentally measured at test time',
                         'source authors fitted normalization; not an independent future assay',
                         'prediction/correlation cannot establish a causal decomposition',
                         'no categorical nuisance-projection architecture tested']
    text = json.dumps(report,indent=2,sort_keys=True)+'\n'
    (ROOT/'crossfitted_scalar_diagnostic.json').write_text(text)
    print('AUDIT_JSON_BEGIN')
    print(text)
    print('AUDIT_JSON_END')


if __name__ == '__main__':
    main()
