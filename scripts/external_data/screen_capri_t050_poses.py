#!/usr/bin/env python3
from __future__ import annotations
import argparse, csv, gzip, hashlib, json, math
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from Bio.Align import PairwiseAligner, substitution_matrices

AA3 = {
    'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H',
    'ILE':'I','LE':'L','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T',
    'TRP':'W','TYR':'Y','VAL':'V'
}
BACKBONE = ('N','CA','C','O')
EXPECTED_NATIVE_SHA = '74879451106f045653f4824c297460ae493385282a2aa37803412fb5cc1083b7'
EXPECTED_ARCHIVE_SHA = 'c158b2cf09628c8189f09398366e4f8663cd1797c5efc08d4b629666992f980f'
EXPECTED_CSV_SHA = '7b5f75e246433f1b7bbddb55177b14ba4595fb085a8f45e325ec9d572814a160'

# Frozen thresholds from docs/EXTERNAL_T050_POSE_GATE_20261006.md
TARGET_NATIVE_COVERAGE_MIN = 0.90
TARGET_IDENTITY_MIN = 0.85
BINDER_NATIVE_COVERAGE_MIN = 0.95
BINDER_IDENTITY_MIN = 0.85
TARGET_FIT_RMSD_MAX = 3.0
BINDER_FIT_RMSD_MAX = 2.5
CA_CUTOFF = 8.0
HEAVY_CUTOFF = 5.0
CLASH_CUTOFF = 2.2
CA_EDGE_RATIO_MIN = 0.5
CA_EDGE_RATIO_MAX = 2.0
HEAVY_PAIR_RATIO_MIN = 0.5
HEAVY_PAIR_RATIO_MAX = 2.0
CA_DESIGN_COVERAGE_MIN = 1.0
HEAVY_DESIGN_COVERAGE_MIN = 0.80
LIGAND_CA_RMSD_MIN = 4.0
CONTACT_SET_CHANGE_MIN = 0.50
NULL_TRANSLATION = 50.0


def canon(x):
    return json.dumps(x, sort_keys=True, separators=(',', ':'), allow_nan=False)


def sha_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def parse_atom_line(line: str):
    if not line.startswith('ATOM'):
        return None
    alt = line[16:17]
    if alt not in (' ', 'A'):
        return None
    resname = line[17:20].strip().upper()
    aa = AA3.get(resname)
    if aa is None:
        return None
    chain = line[21:22].strip()
    atom = line[12:16].strip()
    try:
        resseq = int(line[22:26])
        icode = line[26:27]
        xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=np.float64)
    except ValueError:
        return None
    element = line[76:78].strip().upper() or atom[0].upper()
    return chain, resseq, icode, resname, aa, atom, element, xyz


def parse_structure_lines(lines):
    chains = defaultdict(list)
    key_to_res = {}
    for line in lines:
        item = parse_atom_line(line)
        if item is None:
            continue
        chain, resseq, icode, resname, aa, atom, element, xyz = item
        key = (chain, resseq, icode, resname)
        if key not in key_to_res:
            res = {'chain':chain, 'resseq':resseq, 'icode':icode, 'resname':resname, 'aa':aa, 'atoms':{}, 'elements':{}}
            key_to_res[key] = res
            chains[chain].append(res)
        res = key_to_res[key]
        if atom not in res['atoms']:
            res['atoms'][atom] = xyz
            res['elements'][atom] = element
    return dict(chains)


def parse_pdb_file(path: Path):
    return parse_structure_lines(path.read_text(errors='replace').splitlines())


def iter_models(path: Path):
    serial = None
    source_id = None
    atom_lines = []
    with gzip.open(path, 'rt', errors='replace') as f:
        for line in f:
            if line.startswith('MODEL'):
                if serial is not None and atom_lines:
                    yield serial, source_id, parse_structure_lines(atom_lines)
                serial = int(line.split()[1])
                source_id = None
                atom_lines = []
            elif line.startswith('REMARK   4 FROM'):
                parts = line.split()
                if 'FROM' in parts:
                    i = parts.index('FROM')
                    if i + 1 < len(parts):
                        source_id = parts[i+1]
            elif line.startswith('ATOM'):
                atom_lines.append(line.rstrip('\n'))
            elif line.startswith('ENDMDL'):
                if serial is not None:
                    yield serial, source_id, parse_structure_lines(atom_lines)
                serial = None
                source_id = None
                atom_lines = []
    if serial is not None and atom_lines:
        yield serial, source_id, parse_structure_lines(atom_lines)


def sequence(residues):
    return ''.join(r['aa'] for r in residues)


def global_mapping(native_res, model_res, aligner):
    a, b = sequence(native_res), sequence(model_res)
    alignment = aligner.align(a, b)[0]
    pairs = []
    for (a0,a1),(b0,b1) in zip(*alignment.aligned):
        n = min(a1-a0, b1-b0)
        pairs.extend((a0+k,b0+k) for k in range(n))
    matches = sum(native_res[i]['aa'] == model_res[j]['aa'] for i,j in pairs)
    return {
        'pairs': pairs,
        'mapped': len(pairs),
        'matches': matches,
        'identity': matches / len(pairs) if pairs else 0.0,
        'native_coverage': len(pairs) / len(native_res) if native_res else 0.0,
        'model_coverage': len(pairs) / len(model_res) if model_res else 0.0,
        'native_length': len(native_res),
        'model_length': len(model_res),
    }


def kabsch(moving: np.ndarray, fixed: np.ndarray):
    if moving.shape != fixed.shape or moving.ndim != 2 or moving.shape[1] != 3 or moving.shape[0] < 3:
        raise ValueError('Kabsch requires matched Nx3 arrays with N>=3')
    cm = moving.mean(axis=0)
    cf = fixed.mean(axis=0)
    x = moving - cm
    y = fixed - cf
    u, s, vt = np.linalg.svd(x.T @ y)
    r = u @ vt
    if np.linalg.det(r) < 0:
        u[:, -1] *= -1
        r = u @ vt
    t = cf - cm @ r
    fitted = moving @ r + t
    rmsd = float(np.sqrt(np.mean(np.sum((fitted - fixed) ** 2, axis=1))))
    return r, t, rmsd


def apply_rt(x, r, t):
    return x @ r + t


def self_test_kabsch():
    p = np.array([[0.,0.,0.],[1.,0.,0.],[0.,2.,0.],[0.,0.,3.]])
    th = math.radians(37)
    r0 = np.array([[math.cos(th),-math.sin(th),0.],[math.sin(th),math.cos(th),0.],[0.,0.,1.]])
    q = p @ r0 + np.array([4.,-2.,7.])
    r,t,rmsd = kabsch(p,q)
    if rmsd > 1e-8 or not np.allclose(apply_rt(p,r,t),q,atol=1e-8):
        raise RuntimeError('Kabsch self-test failed')


def residue_ca_arrays(chains, names):
    coords=[]; labels=[]; refs=[]
    for ch in names:
        for i,res in enumerate(chains[ch]):
            if 'CA' in res['atoms']:
                coords.append(res['atoms']['CA'])
                labels.append(f'{ch}:{i}')
                refs.append((ch,i))
    return np.asarray(coords), labels, refs


def ca_contact_metrics(target_chains, binder_res, binder_coords=None):
    tca, tlabels, _ = residue_ca_arrays(target_chains, ('A','B'))
    if binder_coords is None:
        bca = np.asarray([r['atoms']['CA'] for r in binder_res])
    else:
        bca = binder_coords
    d2 = np.sum((bca[:,None,:] - tca[None,:,:])**2, axis=2)
    mask = d2 <= CA_CUTOFF**2
    sets = [set(tlabels[j] for j in np.flatnonzero(mask[i])) for i in range(mask.shape[0])]
    return sets, int(mask.sum())


def target_heavy_grid(target_chains):
    cell=HEAVY_CUTOFF
    grid=defaultdict(list)
    for ch in ('A','B'):
        for ri,res in enumerate(target_chains[ch]):
            for atom,xyz in res['atoms'].items():
                if res['elements'].get(atom,'').upper() == 'H' or atom.upper().startswith('H'):
                    continue
                key=tuple(np.floor(xyz/cell).astype(int))
                grid[key].append((xyz,(ch,ri)))
    return grid


def heavy_metrics(grid, binder_res, r=None, t=None):
    pair_contacts=set(); clash_pairs=0
    cell=HEAVY_CUTOFF
    for bi,res in enumerate(binder_res):
        for atom,xyz0 in res['atoms'].items():
            if res['elements'].get(atom,'').upper() == 'H' or atom.upper().startswith('H'):
                continue
            xyz = apply_rt(xyz0[None,:],r,t)[0] if r is not None else xyz0
            c=tuple(np.floor(xyz/cell).astype(int))
            for dx in (-1,0,1):
                for dy in (-1,0,1):
                    for dz in (-1,0,1):
                        for txyz,tres in grid.get((c[0]+dx,c[1]+dy,c[2]+dz),()):
                            d2=float(np.sum((xyz-txyz)**2))
                            if d2 < CLASH_CUTOFF**2:
                                clash_pairs += 1
                            if d2 <= HEAVY_CUTOFF**2:
                                pair_contacts.add((bi,tres))
    binder_with_contact={bi for bi,_ in pair_contacts}
    return {'residue_pairs':pair_contacts,'pair_count':len(pair_contacts),'binder_positions':binder_with_contact,'severe_clash_atom_pairs':clash_pairs}


def load_csv(path: Path):
    with path.open(newline='') as f:
        rows = list(csv.DictReader(f))
    by_identification = {row['identification']: row for row in rows}
    if len(by_identification) != len(rows):
        raise ValueError('predictor CSV identification values are not unique')
    return rows, by_identification


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--native-pdb',type=Path,required=True)
    ap.add_argument('--predictor-pdb-gz',type=Path,required=True)
    ap.add_argument('--predictor-csv',type=Path,required=True)
    ap.add_argument('--out',type=Path,required=True)
    args=ap.parse_args()

    self_test_kabsch()
    hashes={'native_pdb_sha256':sha_file(args.native_pdb),'predictor_pdb_gz_sha256':sha_file(args.predictor_pdb_gz),'predictor_csv_sha256':sha_file(args.predictor_csv)}
    expected={'native_pdb_sha256':EXPECTED_NATIVE_SHA,'predictor_pdb_gz_sha256':EXPECTED_ARCHIVE_SHA,'predictor_csv_sha256':EXPECTED_CSV_SHA}
    if hashes != expected:
        raise ValueError(f'frozen source hash mismatch: {hashes}')

    native=parse_pdb_file(args.native_pdb)
    if set(('A','B','C')) - set(native):
        raise ValueError('native T050 missing A/B/C')
    if [len(native[x]) for x in ('A','B','C')] != [322,171,82]:
        raise ValueError('native T050 chain lengths changed')
    if any(any(a not in r['atoms'] for a in BACKBONE) for ch in ('A','B','C') for r in native[ch]):
        raise ValueError('native backbone incomplete')

    target_grid=target_heavy_grid(native)
    native_heavy=heavy_metrics(target_grid,native['C'])
    native_ca_sets,native_ca_edges=ca_contact_metrics(native,native['C'])
    design=[i for i,s in enumerate(native_ca_sets) if s and i in native_heavy['binder_positions']]
    if not design:
        raise ValueError('no native design positions')
    native_metrics={
        'design_positions_zero_based':design,
        'design_position_count':len(design),
        'ca_edge_count':native_ca_edges,
        'heavy_residue_pair_count':native_heavy['pair_count'],
        'severe_clash_atom_pairs':native_heavy['severe_clash_atom_pairs'],
    }

    csv_rows, csv_by_identification = load_csv(args.predictor_csv)
    aligner=PairwiseAligner(mode='global', substitution_matrix=substitution_matrices.load('BLOSUM62'), open_gap_score=-10, extend_gap_score=-0.5)
    results=[]; eligible=[]; reasons=Counter(); model_count=0

    for serial,source_id,model in iter_models(args.predictor_pdb_gz):
        model_count += 1
        row={'model_serial':serial,'source_id':source_id,'eligible':False,'rejections':[]}
        src=csv_by_identification.get(source_id)
        if src:
            row['source_metadata']={k:src.get(k) for k in ('identification','classification','dockq','lrms','irms','nclash')}
        missing=[ch for ch in ('A','B','C') if ch not in model]
        if missing:
            row['rejections'].append('missing_required_chain')
            row['missing_chains']=missing
            results.append(row); reasons.update(row['rejections']); continue

        maps={ch:global_mapping(native[ch],model[ch],aligner) for ch in ('A','B','C')}
        row['mapping']={ch:{k:v for k,v in maps[ch].items() if k!='pairs'} for ch in maps}
        for ch in ('A','B'):
            if maps[ch]['native_coverage'] < TARGET_NATIVE_COVERAGE_MIN or maps[ch]['identity'] < TARGET_IDENTITY_MIN:
                row['rejections'].append(f'target_{ch}_mapping_threshold')
        if maps['C']['native_coverage'] < BINDER_NATIVE_COVERAGE_MIN or maps['C']['identity'] < BINDER_IDENTITY_MIN:
            row['rejections'].append('binder_C_mapping_threshold')
        if row['rejections']:
            results.append(row); reasons.update(row['rejections']); continue

        moving=[]; fixed=[]
        for ch in ('A','B'):
            for ni,mi in maps[ch]['pairs']:
                nr,mr=native[ch][ni],model[ch][mi]
                if nr['aa']==mr['aa'] and 'CA' in nr['atoms'] and 'CA' in mr['atoms']:
                    moving.append(mr['atoms']['CA']); fixed.append(nr['atoms']['CA'])
        if len(moving) < 50:
            row['rejections'].append('insufficient_target_fit_atoms')
            results.append(row); reasons.update(row['rejections']); continue
        rt,tt,target_rmsd=kabsch(np.asarray(moving),np.asarray(fixed))
        row['target_fit']={'mapped_ca_atoms':len(moving),'rmsd':target_rmsd}
        if target_rmsd > TARGET_FIT_RMSD_MAX:
            row['rejections'].append('target_fit_rmsd')
            results.append(row); reasons.update(row['rejections']); continue

        moving=[]; fixed=[]; mapped_res_complete=0
        for ni,mi in maps['C']['pairs']:
            nr,mr=native['C'][ni],model['C'][mi]
            if nr['aa'] != mr['aa']:
                continue
            if all(a in nr['atoms'] and a in mr['atoms'] for a in BACKBONE):
                mapped_res_complete += 1
                for a in BACKBONE:
                    moving.append(nr['atoms'][a])
                    fixed.append(apply_rt(mr['atoms'][a][None,:],rt,tt)[0])
        row['binder_fit_mapped_complete_residues']=mapped_res_complete
        if mapped_res_complete / len(native['C']) < BINDER_NATIVE_COVERAGE_MIN:
            row['rejections'].append('binder_complete_backbone_mapping')
            results.append(row); reasons.update(row['rejections']); continue
        rb,tb,binder_rmsd=kabsch(np.asarray(moving),np.asarray(fixed))
        row['binder_fit']={'mapped_backbone_atoms':len(moving),'rmsd':binder_rmsd}
        if binder_rmsd > BINDER_FIT_RMSD_MAX:
            row['rejections'].append('binder_fit_rmsd')
            results.append(row); reasons.update(row['rejections']); continue

        native_bca=np.asarray([r['atoms']['CA'] for r in native['C']])
        derived_bca=apply_rt(native_bca,rb,tb)
        ca_sets,ca_edges=ca_contact_metrics(native,native['C'],derived_bca)
        ca_cov=sum(bool(ca_sets[i]) for i in design)/len(design)
        ca_ratio=ca_edges/native_ca_edges if native_ca_edges else float('inf')
        changed=sum(ca_sets[i] != native_ca_sets[i] for i in design)/len(design)
        ligand_rmsd=float(np.sqrt(np.mean(np.sum((derived_bca-native_bca)**2,axis=1))))
        row['ca_geometry']={'design_contact_coverage':ca_cov,'edge_count':ca_edges,'edge_ratio_vs_native':ca_ratio,'design_contact_set_change_fraction':changed,'ligand_ca_rmsd_fixed_target_frame':ligand_rmsd}
        if ca_cov < CA_DESIGN_COVERAGE_MIN: row['rejections'].append('ca_design_contact_retention')
        if not (CA_EDGE_RATIO_MIN <= ca_ratio <= CA_EDGE_RATIO_MAX): row['rejections'].append('ca_interface_burden')
        if ligand_rmsd < LIGAND_CA_RMSD_MIN: row['rejections'].append('pose_not_distinct_ligand_rmsd')
        if changed < CONTACT_SET_CHANGE_MIN: row['rejections'].append('pose_not_distinct_contact_sets')
        if row['rejections']:
            results.append(row); reasons.update(row['rejections']); continue

        hm=heavy_metrics(target_grid,native['C'],rb,tb)
        hcov=sum(i in hm['binder_positions'] for i in design)/len(design)
        hratio=hm['pair_count']/native_heavy['pair_count'] if native_heavy['pair_count'] else float('inf')
        row['heavy_geometry']={'design_contact_coverage':hcov,'residue_pair_count':hm['pair_count'],'residue_pair_ratio_vs_native':hratio,'severe_clash_atom_pairs':hm['severe_clash_atom_pairs']}
        if hcov < HEAVY_DESIGN_COVERAGE_MIN: row['rejections'].append('heavy_design_contact_retention')
        if not (HEAVY_PAIR_RATIO_MIN <= hratio <= HEAVY_PAIR_RATIO_MAX): row['rejections'].append('heavy_interface_burden')
        if hm['severe_clash_atom_pairs'] != 0: row['rejections'].append('severe_clash')
        if not row['rejections']:
            row['eligible']=True
            eligible.append(serial)
            row['derived_binder_transform']={'rotation':rb.tolist(),'translation':tb.tolist()}
        else:
            reasons.update(row['rejections'])
        results.append(row)

    if model_count != len(csv_rows):
        raise ValueError(f'archive/CSV model count mismatch {model_count} vs {len(csv_rows)}')

    # Deterministic no-contact control.
    tca,_,_=residue_ca_arrays(native,('A','B'))
    bca=np.asarray([r['atoms']['CA'] for r in native['C']])
    direction=bca.mean(axis=0)-tca.mean(axis=0)
    norm=float(np.linalg.norm(direction))
    direction=direction/norm if norm>1e-12 else np.array([1.,0.,0.])
    shift=direction*NULL_TRANSLATION
    g0_sets,g0_edges=ca_contact_metrics(native,native['C'],bca+shift)
    g0_design_edges=sum(bool(g0_sets[i]) for i in design)
    null_control={'translation_angstrom':NULL_TRANSLATION,'translation_vector':shift.tolist(),'ca_edge_count':g0_edges,'design_positions_with_ca_contact':g0_design_edges,'verified_no_contact':bool(g0_design_edges==0)}

    out={
        'schema_version':1,'date':'2026-10-06','score_blind':True,'model_outputs_read':False,'novelty_claim':'NONE',
        'source_hashes':hashes,'thresholds':{
            'target_native_coverage_min':TARGET_NATIVE_COVERAGE_MIN,'target_identity_min':TARGET_IDENTITY_MIN,
            'binder_native_coverage_min':BINDER_NATIVE_COVERAGE_MIN,'binder_identity_min':BINDER_IDENTITY_MIN,
            'target_fit_rmsd_max':TARGET_FIT_RMSD_MAX,'binder_fit_rmsd_max':BINDER_FIT_RMSD_MAX,
            'ca_cutoff':CA_CUTOFF,'heavy_cutoff':HEAVY_CUTOFF,'clash_cutoff':CLASH_CUTOFF,
            'ca_design_coverage_min':CA_DESIGN_COVERAGE_MIN,'heavy_design_coverage_min':HEAVY_DESIGN_COVERAGE_MIN,
            'ca_edge_ratio_range':[CA_EDGE_RATIO_MIN,CA_EDGE_RATIO_MAX],'heavy_pair_ratio_range':[HEAVY_PAIR_RATIO_MIN,HEAVY_PAIR_RATIO_MAX],
            'ligand_ca_rmsd_min':LIGAND_CA_RMSD_MIN,'contact_set_change_min':CONTACT_SET_CHANGE_MIN,
        },
        'native_metrics':native_metrics,'models_scanned':model_count,'eligible_models':eligible,
        'primary_model_serial':min(eligible) if eligible else None,'rejection_reason_counts':dict(reasons),
        'null_control':null_control,'models':results,
        'status':'POSE_GATE_PASS_SINGLE_FAMILY_FEASIBILITY_ONLY' if eligible and null_control['verified_no_contact'] else 'POSE_GATE_FAIL_NO_CONTACT_RETAINING_COMPETING_POSE',
        'guardrails':['CAPRI classification/DockQ is recorded but never used for eligibility or tie-breaking.','Derived G- applies only a rigid transform to the unchanged native binder; target and native binder internal coordinates stay fixed.','Thresholds are frozen before this archive-wide scan and are not relaxed after results.','A pass authorizes a single-family feasibility baseline only, not family-level generalization, binding, or novelty.']
    }
    out['result_sha256_without_self_field']=hashlib.sha256(canon(out).encode()).hexdigest()
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print(canon({'status':out['status'],'models_scanned':model_count,'eligible_models':eligible,'primary':out['primary_model_serial'],'native_design_positions':len(design),'rejection_reason_counts':dict(reasons),'null_control':null_control}))

if __name__=='__main__':
    main()
