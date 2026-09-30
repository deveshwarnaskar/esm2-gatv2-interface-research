"""Matched-budget training control for intrachain source/geometry correspondence.

The source-index cycle is nonphysical. It tests whether the structural neighbor
identity helps beyond masked sequence, receiving degrees and edge-feature values.
Independent confirmation is handled separately after dataset lock.
"""
import argparse
from dataclasses import asdict
from pathlib import Path
from .data.dataset import canonical_json, read_manifest
from .successor import EXPECTED_INNER, EXPECTED_PARENT, SEEDS
from .training.diagnostic import DiagnosisConfig, fit

def run(manifest, output, seed):
    if seed not in SEEDS:raise ValueError('Unregistered seed')
    doc=read_manifest(manifest)
    if doc['sha256']!=EXPECTED_INNER or doc['payload']['metadata'].get('parent_manifest_sha256')!=EXPECTED_PARENT:
        raise ValueError('Wrong train-derived manifest')
    counts={s:sum(r['split']==s for r in doc['payload']['records']) for s in ('train','val','test')}
    if counts!={'train':228,'val':64,'test':0}:raise ValueError('Wrong train-derived counts')
    config=DiagnosisConfig(factorized_mode='intra',factorized_attention='gatv2',
                           intra_graph_control='source_cycle',geometry='ca',
                           connectivity='8',after_layer=3,learning_rate=.001,
                           hidden_dim=175,batch_size=4,epochs=5,seed=seed,
                           mask_seed=49317,device='cpu')
    report=fit(manifest,output,config)
    if report['parameters']!=229776 or report['test_evaluated']:
        raise ValueError('Capacity or holdout invariant failed')
    Path(output,'registered_control.json').write_text(canonical_json({
        'name':'intra_source_cycle_175','seed':seed,'config':asdict(config),
        'inner_sha256':doc['sha256'],'original_holdouts_scored':False,
        'nonphysical_control':True})+'\n')
    return report

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--manifest',required=True)
    p.add_argument('--output',required=True);p.add_argument('--seed',type=int,choices=SEEDS,required=True)
    a=p.parse_args();r=run(a.manifest,a.output,a.seed)
    print(canonical_json({'seed':a.seed,'development_family_nll':r['validation']['family_macro']['nll']}))
