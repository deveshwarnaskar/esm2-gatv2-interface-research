#!/usr/bin/env python3
"""Verify saved structure-discovery counts and their monotone gate bound."""
import argparse
import hashlib
import json
from pathlib import Path

from verify_v7_family_aggregate import verify


def pair_key(a,b):
    return '|'.join(sorted([a,b]))


def run(directory):
    verify(directory)
    payload=(directory/'rcsb_pair_upper_bound.json').read_bytes()
    digest=hashlib.sha256(payload).hexdigest()
    assert digest=='a55407df869bd6d72125ea76b33c2f8659fcb4b5a88a36cca019aefe978e767b'
    bound=json.loads(payload)
    screen=json.loads((directory/'screen.json').read_text())
    clean=[u for u in screen['units'] if not u['anchor_tainted']]
    pairs=bound['pair_results']
    expected_pairs={pair_key(u['protein'],u[k]) for u in clean for k in ['increase_partner','decrease_partner']}
    assert set(pairs)==expected_pairs
    for key,p in pairs.items():
        assert key=='|'.join(sorted(p['accessions'])) or set(key.split('|'))==set(p['accessions'])
        assert p['pdb_entry_count']==len(p['pdb_ids'])==len(set(p['pdb_ids']))
    available=[u for u in clean if all(pairs[pair_key(u['protein'],u[k])]['pdb_entry_count']>0 for k in ['increase_partner','decrease_partner'])]
    clean_by_key={(u['case_key'],u['increase_partner'],u['decrease_partner']):u for u in available}
    saved_by_key={(u['case_key'],u['increase_partner'],u['decrease_partner']):u for u in bound['upper_bound_paired_units']}
    assert set(clean_by_key)==set(saved_by_key) and len(saved_by_key)==len(bound['upper_bound_paired_units'])
    for key,u in saved_by_key.items():
        for name in clean_by_key[key]:assert u[name]==clean_by_key[key][name]
        for kind in ['increase','decrease']:
            assert u[kind+'_pdb_ids']==pairs[pair_key(u['protein'],u[kind+'_partner'])]['pdb_ids']
    m={p:c['family_id'] for c in screen['mutation_components'] for p in c['members']}
    p={p:c['family_id'] for c in screen['partner_components'] for p in c['members']}
    counts={
        'clean_units_input':len(clean),'unique_protein_partner_pairs':len(pairs),
        'pairs_with_any_rcsb_entry':sum(v['pdb_entry_count']>0 for v in pairs.values()),
        'upper_bound_paired_units':len(available),
        'upper_bound_mutation_publication_cases':len({u['case_key'] for u in available}),
        'upper_bound_mutated_family_components':len({m[u['protein']] for u in available}),
        'upper_bound_partner_family_components':len({p[u[k]] for u in available for k in ['increase_partner','decrease_partner']}),
    }
    assert counts==bound['counts']
    deficits={k:bound['primary_minimums'][k]-counts['upper_bound_'+k] for k in bound['primary_minimums']}
    impossible=any(v>0 for v in deficits.values())
    assert impossible and bound['primary_gate_impossible_from_cooccurrence_upper_bound']
    return {'schema_version':1,'pinned_commit':'5fc706e2ab0214fe852a921a63dd95351693f951',
            'scope':'saved_discovery_and_monotone_bound_validation_only','source_sha256':digest,
            'verified_counts':counts,'primary_minimums':bound['primary_minimums'],
            'optimistic_upper_bound_deficits':deficits,'primary_gate_impossible':impossible,
            'rcsb_queries_repeated':False,'coordinate_filters_run':False,'all_checks_passed':True}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-directory',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();result=run(args.source_directory)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,sort_keys=True,indent=2)+'\n')
    print(json.dumps({'all_checks_passed':True,'primary_gate_impossible':True}))
