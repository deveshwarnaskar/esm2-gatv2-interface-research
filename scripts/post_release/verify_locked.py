"""Read-only verification of the frozen independent cohort and its audit trail."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path


def canonical(obj):
    return json.dumps(obj, sort_keys=True, separators=(',', ':'), allow_nan=False)


def digest(obj):
    return hashlib.sha256(canonical(obj).encode()).hexdigest()


def check_doc(path):
    doc = json.loads(path.read_text())
    assert digest({k: v for k, v in doc.items() if k != 'sha256'}) == doc['sha256'], path
    return doc


def verify(root):
    root = Path(root)
    history = check_doc(root / 'historical_exclusion_catalog.json')
    screened = check_doc(root / 'screened_families_extended.json')
    uniprot = check_doc(root / 'screened_uniprot.json')
    manifest = json.loads((root / 'independent_manifest_extended.json').read_text())
    audit = json.loads((root / 'structure_audit_extended.json').read_text())
    assert digest(manifest['payload']) == manifest['sha256'] == audit['manifest_sha256']
    meta = manifest['payload']['metadata']
    assert meta['historical_catalog_sha256'] == history['sha256'] == screened['historical_catalog_sha256'] == uniprot['historical_catalog_sha256']
    assert meta['screened_families_sha256'] == uniprot['sha256'] == audit['screened_families_sha256']
    assert meta['source_catalog_sha256'] == screened['source_catalog_sha256'] == uniprot['source_catalog_sha256']
    assert uniprot['screened_families_sha256'] == screened['sha256']
    assert meta['mask_seed'] == 49317 and meta['mask_fraction'] == .15 and meta['cutoff_angstrom'] == 8
    assert meta['original_validation_or_final_scored'] is False
    records = manifest['payload']['records']
    assert len(records) == audit['accepted'] == meta['requested'] == 64
    ids = [r['example_id'] for r in records]
    assert ids == sorted(ids) and len(set(ids)) == 64 and set(ids) == set(audit['accepted_ids'])
    selected = {r['id']: r for r in uniprot['representatives']}
    old_ids = {r['pdb_id'].upper() for r in history['records']}
    old_seqs = {s for r in history['records'] for s in r['sequences']}
    families = []
    altlocs = []
    dates = []
    for r in records:
        pdb = r['pdb_id']
        assert r['example_id'] == 'rcsb_' + pdb and pdb not in old_ids and pdb in selected
        assert r['split'] == 'val' and r['cluster_id'] == 'rcsb_family_' + selected[pdb]['family_id']
        assert r['provenance']['diagnostic_component'] == selected[pdb]['family_id']
        assert r['provenance']['release_date'] == selected[pdb]['release_date']
        assert '2024-06-01' <= selected[pdb]['release_date'][:10] <= '2026-06-01'
        assert r['provenance']['source_url'] == f'https://files.rcsb.org/download/{pdb}-assembly1.cif'
        assert r['source_hashes'] == [r['provenance']['source_sha256']] * 2
        assert r['provenance']['resolution'] <= 3.0
        assert r['provenance']['binder_interface_ca_residues'] >= 5
        assert r['provenance']['ca_edges'] >= 5
        families.append(r['provenance']['diagnostic_component'])
        altlocs.append(max(r['provenance']['alternate_backbone_atoms']))
        dates.append(selected[pdb]['release_date'][:10])
        for role in ('binder', 'target'):
            c = r[role]
            assert 30 <= len(c['sequence']) <= 256
            assert set(c['sequence']) <= set('ACDEFGHIKLMNPQRSTVWY')
            assert c['sequence'] not in old_seqs
            assert len(c['backbone']) == len(c['atom_mask']) == len(c['residue_ids']) == len(c['sequence'])
        assert len(r['binder']['sequence']) + len(r['target']['sequence']) <= 384
        assert len(r['binder']['sequence']) <= len(r['target']['sequence'])
    assert len(set(families)) == 64
    assert len(set(r['example_id'] for r in records) & set(audit_r['id'] for audit_r in audit['rejections'])) == 0
    report = {'manifest_sha256': manifest['sha256'], 'historical_catalog_sha256': history['sha256'],
              'screened_family_count': screened['family_count'],
              'screened_uniprot_family_count': uniprot['remaining_families'],
              'accepted_family_count': len(set(families)), 'release_span': [min(dates), max(dates)],
              'rejections': dict(Counter(x['reason'] for x in audit['rejections'])),
              'accepted_with_resolved_backbone_altlocs': sum(n > 0 for n in altlocs),
              'historical_overlap_by_pdb_or_exact_observed_chain': False,
              'original_holdout_scored': False}
    print(canonical(report))
    return report


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root', type=Path)
    args = parser.parse_args()
    verify(args.root)
