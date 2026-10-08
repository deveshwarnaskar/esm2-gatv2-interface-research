#!/usr/bin/env python3
"""Audit saved development arithmetic and a generic ordering contract.

No training, new domain predictions, or confirmation scoring. Outputs aggregates.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


EXPECTED = {
    'evaluation.json': '347f18153d69deddba3263580d5277e914a87b0fc8a0e4d46bbb39ca096ae2f0',
    'split_manifest.json': 'b7e33745f41a774dccded264aa309e3ad1cc458991c92abc9d1e3af625d80256',
}


def stable_json(value):
    return json.dumps(value,sort_keys=True,separators=(',',':'))


def role_keyed_order(case,preferred,other):
    digest=hashlib.sha256(stable_json({'case_key':case,'increase_partner':preferred,'decrease_partner':other}).encode()).hexdigest()
    first_preferred=int(digest[-1],16)%2==0
    return (preferred,other) if first_preferred else (other,preferred)


def outcome_blind_order(case,left,right):
    pair=sorted([left,right])
    digest=hashlib.sha256(stable_json({'case_key':case,'unordered_items':pair}).encode()).hexdigest()
    return tuple(pair) if int(digest[-1],16)%2==0 else tuple(reversed(pair))


def run(directory):
    data={};hashes={}
    for name,expected in EXPECTED.items():
        payload=(directory/name).read_bytes();digest=hashlib.sha256(payload).hexdigest()
        assert digest==expected,name
        hashes[name]=digest;data[name]=json.loads(payload)
    evaluation,split=data['evaluation.json'],data['split_manifest.json']
    assert evaluation['confirmation'] is None and not evaluation['development_pass']
    assert evaluation['partition_stats']==split['partition_stats']
    assert evaluation['hashes']['split_manifest_sha256']==hashes['split_manifest.json']
    rows=[r for r in split['rows'] if r['partition']=='development']
    assert len(rows)==33
    labels=np.array([r['label_first_is_increase'] for r in rows],dtype=float)
    components=sorted({r['component_id'] for r in rows})
    assert len(components)==7
    indices={c:[i for i,r in enumerate(rows) if r['component_id']==c] for c in components}
    arm_means={};arm_components={};largest_error=0.0
    for arm,obj in evaluation['development'].items():
        runs=obj['seed_runs'];assert [r['seed'] for r in runs]==[7,17,27]
        component_runs=[]
        for r in runs:
            p=np.asarray(r['development_probabilities'],dtype=np.float32)
            assert len(p)==len(rows) and np.isfinite(p).all() and ((p>=0)&(p<=1)).all()
            p=np.clip(p,1e-7,1-1e-7)
            losses=-(labels*np.log(p)+(1-labels)*np.log(1-p))
            byc={c:float(losses[ix].mean()) for c,ix in indices.items()}
            assert set(byc)==set(r['development']['component_losses'])
            err=max(abs(byc[c]-r['development']['component_losses'][c]) for c in components)
            err=max(err,abs(float(np.mean(list(byc.values())))-r['development']['macro_log_loss']))
            largest_error=max(largest_error,err);assert err<1e-12
            history=r['training']['history']
            selected=[h for h in history if h['epoch']==r['training']['best_epoch']]
            assert len(selected)==1
            assert abs(selected[0]['dev_macro_log_loss']-r['development']['macro_log_loss'])<1e-12
            assert selected[0]['dev_macro_log_loss']<=min(h['dev_macro_log_loss'] for h in history)+1e-8
            component_runs.append(byc)
        arm_components[arm]={c:float(np.mean([v[c] for v in component_runs])) for c in components}
        arm_means[arm]=float(np.mean(list(arm_components[arm].values())))
    comparison=evaluation['development_C_minus_B']
    differences=np.array([arm_components['C_joint_target_switch'][c]-arm_components['B_independent_partner'][c] for c in components])
    for i,c in enumerate(components):assert abs(differences[i]-comparison['per_component_seed_averaged_difference'][c])<1e-12
    assert abs(float(differences.mean())-comparison['observed_C_minus_B_macro_log_loss'])<1e-12
    rng=np.random.default_rng(comparison['bootstrap_seed'])
    sampled=rng.integers(0,len(components),size=(comparison['bootstrap_repeats'],len(components)))
    ci=np.quantile(differences[sampled].mean(axis=1),[.025,.975])
    assert np.max(np.abs(ci-np.array(comparison['ci95'])))<1e-12
    development_pass=bool(differences.mean()<0 and ci[1]<0)
    assert development_pass==evaluation['development_pass']==False

    # Check family metadata only across partitions; do not score confirmation.
    family_sets={}
    for part in ['train','development','confirmation']:
        subset=[r for r in split['rows'] if r['partition']==part]
        family_sets[part]=({r['mutation_family'] for r in subset},
                          {r[k] for r in subset for k in ['partner_1_family','partner_0_family']})
    for a,b in [('train','development'),('train','confirmation'),('development','confirmation')]:
        assert not any(family_sets[a][k]&family_sets[b][k] for k in [0,1])

    # Metamorphic test: changing only outcome roles must not change blind ordering.
    role_changes=0;blind_changes=0
    for i in range(1000):
        case=f'anonymous-case-{i}';a=f'item-{2*i}';b=f'item-{2*i+1}'
        role_changes+=role_keyed_order(case,a,b)!=role_keyed_order(case,b,a)
        blind_changes+=outcome_blind_order(case,a,b)!=outcome_blind_order(case,b,a)
    assert role_changes>0 and blind_changes==0
    reproduced=0;actual_changes=0
    for r in rows:
        preferred=r['partner_1'] if r['label_first_is_increase'] else r['partner_0']
        other=r['partner_0'] if r['label_first_is_increase'] else r['partner_1']
        observed=(r['partner_1'],r['partner_0'])
        assert role_keyed_order(r['case_key'],preferred,other)==observed
        reproduced+=1
        actual_changes+=role_keyed_order(r['case_key'],other,preferred)!=observed

    return {
        'schema_version':1,'pinned_commit':'9615868f085030676e6c64ae84f885971c1f4b67',
        'scope':'saved_development_arithmetic_and_generic_ordering_contract',
        'source_sha256':hashes,'development_rows':len(rows),'development_components':len(components),
        'seed_mean_primary_losses':arm_means,'max_metric_reproduction_error':largest_error,
        'C_minus_B':float(differences.mean()),'ci95':ci.tolist(),'development_gate_pass':development_pass,
        'family_metadata_disjoint':True,'confirmation_result_is_null':True,
        'bootstrap_accounts_for_model_selection':False,'model_training_repeated':False,
        'ordering_contract':{'synthetic_cases':1000,'role_keyed_order_changes':role_changes,
                             'outcome_blind_control_changes':blind_changes,
                             'development_orders_reproduced':reproduced,
                             'development_orders_changed_by_role_exchange':actual_changes,
                             'declared_orientation_uses_outcome':split['orientation_uses_outcome'],
                             'literal_outcome_blind_contract_pass':False,
                             'prediction_leakage_demonstrated':False},
        'novelty_verdict_from_metrics':'NOT_INFERABLE','all_requested_audit_checks_completed':True,
    }


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source-directory',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args();r=run(args.source_directory)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(r,sort_keys=True,indent=2)+'\n')
    print(json.dumps({'checks_completed':True,'development_gate_pass':r['development_gate_pass'],
                      'ordering_contract_pass':r['ordering_contract']['literal_outcome_blind_contract_pass']}))
