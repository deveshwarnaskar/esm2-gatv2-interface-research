"""Single-pass score of locked post-release families with archived fixed models.

This module refuses old split manifests and never fits or selects on the new
complexes. Artifact configurations and the ESM backbone digest are checked.
"""
import argparse
from dataclasses import asdict, replace
from pathlib import Path
import torch
from .data.dataset import canonical_json, read_manifest, make_loader
from .training.diagnostic import (DiagnosisConfig, DiagnosticDataset,
                                  make_model, cycle_intra_sources)
from .training.trainer import backbone_digest
from .evaluation.runner import evaluate
from .evaluation.metrics import paired_difference, summarize_seeds
from .successor import EXPECTED_INNER, SEEDS

ARMS={
    'intra':('intra',84033,None),
    'intra_wide':('intra',229776,None),
    'sequence_wide':('sequence',229441,None),
    'pose_wide':('pose',229776,None),
    'joint':('joint',229507,None),
    'intra_source_cycle_175':('intra',229776,'source_cycle'),
}

FUTURE_18_SHA='1a1e1007dd03d52e9a2ccfcf9ad79dbed98fa15c05aed9f20452485fcefb896c'

def confirm(manifest, artifacts, output, manifest_sha, expected_families=64):
    doc=read_manifest(manifest)
    if doc['sha256']!=manifest_sha:raise ValueError('Unregistered independent manifest')
    if expected_families not in (18,64):raise ValueError('Unsupported family count')
    if expected_families==18 and doc['sha256']!=FUTURE_18_SHA:
        raise ValueError('Exploratory family count requires locked future manifest')
    records=doc['payload']['records'];meta=doc['payload']['metadata']
    requested=24 if expected_families==18 else 64
    if (len(records)!=expected_families or
        len({r['provenance']['diagnostic_component'] for r in records})!=expected_families
        or any(r['split']!='val' or not r['example_id'].startswith('rcsb_') or
               r['provenance']['release_date'][:10]<'2024-06-01' for r in records)
        or meta['original_validation_or_final_scored'] or meta['requested']!=requested):
        raise ValueError('Independent family and holdout gate failed')
    torch.set_num_threads(1)
    artifacts=Path(artifacts);output=Path(output);output.mkdir(parents=True,exist_ok=False)
    reports={};base=None;sha=None
    for arm,(mode,params,control) in ARMS.items():
        arm_runs=[]
        for seed in SEEDS:
            checkpoint=artifacts/arm/f'seed_{seed}'/'best.pt'
            c=torch.load(checkpoint,map_location='cpu',weights_only=True)
            config=DiagnosisConfig(**c['config']);config.validate()
            if (c['manifest_sha']!=EXPECTED_INNER or config.seed!=seed or
                config.factorized_mode!=mode or config.intra_graph_control!=control or
                config.epochs!=5 or config.mask_seed!=49317 or config.mask_fraction!=.15 or
                config.after_layer!=3 or config.connectivity!='8' or config.geometry!='ca'):
                raise ValueError(f'Archived run protocol mismatch: {arm}/{seed}')
            model=make_model(config)
            if (sum(p.numel() for p in model.adapter.parameters())!=params or
                backbone_digest(model.backbone)!=c['backbone_sha']):
                raise ValueError(f'Archived model/ESM checksum mismatch: {arm}/{seed}')
            if sha is None:sha=c['backbone_sha']
            if sha!=c['backbone_sha']:raise ValueError('Models use different ESM checkpoints')
            model.adapter.load_state_dict(c['adapter'],strict=True)
            alphabet=model.backbone.alphabet
            dataset=DiagnosticDataset(manifest,'val',alphabet,config)
            loader=make_loader(dataset)
            if base is None:base=evaluate(model.backbone,loader,alphabet,plain=True)
            prediction=evaluate(model,loader,alphabet)
            paired_difference(prediction['rows'],base['rows'])
            arm_runs.append(prediction)
            if arm=='intra_wide':
                # Same trained model, altered source identity and exactly the
                # same native mask; this is an acute information ablation.
                def transformed(sample):
                    return replace(sample.example,graph=cycle_intra_sources(
                        sample.example.graph,sample.example_id))
                reports.setdefault('intra_wide_acute_cycle',[]).append(
                    evaluate(model,make_loader(dataset),alphabet,transform=transformed))
        reports[arm]=arm_runs
    summary={arm:summarize_seeds(runs,base['rows']) for arm,runs in reports.items()}
    comparisons={}
    for a,b in [('intra_wide','sequence_wide'),('intra_wide','intra_source_cycle_175'),
                ('intra_wide','intra_wide_acute_cycle'),('intra','sequence_wide'),
                ('intra','intra_wide'),('pose_wide','sequence_wide'),
                ('pose_wide','intra_wide'),('joint','intra_wide'),
                ('joint','sequence_wide'),('joint','pose_wide')]:
        # Paired seed-averaged rows in `summarize_seeds` are not returned, so
        # reproduce them using the aligned per-example rows.
        def averaged(arm):
            maps=[{r['example_id']:r for r in x['rows']} for x in reports[arm]]
            out=[]
            for ref in base['rows']:
                row=dict(maps[0][ref['example_id']]);row['nll']=sum(m[ref['example_id']]['nll'] for m in maps)/len(maps)
                out.append(row)
            return out
        comparisons[a+'_minus_'+b]=paired_difference(averaged(a),averaged(b))
    report={'schema':1,'independent_manifest_sha256':doc['sha256'],
            'source_catalog_sha256':meta['source_catalog_sha256'],
            'historical_exclusion_sha256':meta['historical_catalog_sha256'],
            'backbone_sha256':sha,'new_family_count':expected_families,'original_holdout_evaluated':False,
            'baseline':base,'arms':reports,'seed_averaged':summary,
            'paired_comparisons':comparisons,
            'interpretation_limits':['masked native reconstruction, not binding affinity',
               'source-cycle is nonphysical',
               'multiple exploratory comparisons and limited family bootstrap',
               'RCSB post-release data are still public PDB structures']}
    (output/'independent_results.json').write_text(canonical_json(report)+'\n')
    print(canonical_json({'manifest_sha256':doc['sha256'],
          'baseline_family_nll':base['family_macro']['nll'],
          'arm_family_nll':{k:v['metrics']['family_macro']['nll'] for k,v in summary.items()},
          'contrasts':{k:(v['delta_nll'],v['ci95']) for k,v in comparisons.items()}}))
    return report

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--manifest',required=True)
    p.add_argument('--artifacts',required=True);p.add_argument('--output',required=True)
    p.add_argument('--manifest-sha',required=True)
    p.add_argument('--expected-families',type=int,default=64)
    a=p.parse_args();confirm(a.manifest,a.artifacts,a.output,a.manifest_sha,
                             a.expected_families)
