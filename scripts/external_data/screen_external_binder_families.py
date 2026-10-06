#!/usr/bin/env python3
from __future__ import annotations
import gzip, hashlib, json, sys
from collections import defaultdict
from pathlib import Path

ROOT = Path('/home/dev/esm2-gatv2-interface-research')
sys.path.insert(0, str(ROOT / 'src'))
from Bio.Align import PairwiseAligner, substitution_matrices

def domain_aware_homology_stats(a, b, *, aligner=None):
    if not a or not b:
        raise ValueError("nonempty protein sequences required")
    if a == b:
        n = len(a)
        return dict(identity=1.0, aligned=n, shorter_coverage=1.0, longer_coverage=1.0, whole_chain=True, embedded_domain=bool(n >= 40))
    if min(len(a), len(b)) / max(len(a), len(b)) < 0.40:
        return None
    aligner = aligner or PairwiseAligner(mode="local", substitution_matrix=substitution_matrices.load("BLOSUM62"), open_gap_score=-10, extend_gap_score=-0.5)
    alignment = next(iter(aligner.align(a, b)), None)
    if alignment is None:
        return None
    aligned = matches = 0
    for (a0, a1), (b0, b1) in zip(*alignment.aligned):
        aligned += a1 - a0
        matches += sum(x == y for x, y in zip(a[a0:a1], b[b0:b1]))
    if not aligned:
        return None
    identity = matches / aligned
    shorter_coverage = aligned / min(len(a), len(b))
    longer_coverage = aligned / max(len(a), len(b))
    whole_chain = bool(identity >= 0.30 and aligned / len(a) >= 0.80 and aligned / len(b) >= 0.80)
    embedded_domain = bool(identity >= 0.40 and aligned >= 40 and shorter_coverage >= 0.80 and longer_coverage >= 0.40)
    if not (whole_chain or embedded_domain):
        return None
    return dict(identity=float(identity), aligned=int(aligned), shorter_coverage=float(shorter_coverage), longer_coverage=float(longer_coverage), whole_chain=whole_chain, embedded_domain=embedded_domain)

def sequence_components_domain_aware(sequences):
    unique = sorted(set(sequences))
    parent = list(range(len(unique)))
    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    aligner = PairwiseAligner(mode="local", substitution_matrix=substitution_matrices.load("BLOSUM62"), open_gap_score=-10, extend_gap_score=-0.5)
    comparisons = 0
    for i, a in enumerate(unique):
        for j in range(i):
            comparisons += 1
            if domain_aware_homology_stats(a, unique[j], aligner=aligner):
                parent[find(i)] = find(j)
    members = {}
    for i, sequence in enumerate(unique):
        members.setdefault(find(i), []).append(sequence)
    mapping = {}
    for group in members.values():
        gid = "seq_" + hashlib.sha256(json.dumps(sorted(group), separators=(",",":"), sort_keys=True).encode()).hexdigest()[:16]
        for sequence in group:
            mapping[sequence] = gid
    return mapping, comparisons

CAPRI_MANIFEST = ROOT / 'results/external_capri_binder_queue_20261006/manifest.json'
SOURCE_MANIFEST = ROOT / 'results/external_binder_source_freeze_20261006/source_manifest.json'
HISTORY = ROOT / 'results/post_release_initial_20260930/historical_exclusion_catalog.json.gz'
POST64_PARTS = [ROOT / f'results/post_release_independent_20261001/manifest.json.gz.part0{i}' for i in range(3)]
FUTURE18 = ROOT / 'results/post_release_future_20261001/manifest.json.gz'
DOCKGROUND = ROOT / 'results/dockground_successor_family_screen_20261005/family_components.json'
OUT = ROOT / 'results/external_binder_family_screen_20261006'
AA20 = set('ACDEFGHIKLMNPQRSTVWY')


def canon(x):
    return json.dumps(x, sort_keys=True, separators=(',', ':'), allow_nan=False)


def sha_file(p: Path):
    h = hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda: f.read(1024 * 1024), b''):
            h.update(b)
    return h.hexdigest()


def sha_bytes(b: bytes):
    return hashlib.sha256(b).hexdigest()


def load_json(p: Path):
    return json.loads(p.read_text())


def load_gz(p: Path):
    with gzip.open(p, 'rt') as f:
        return json.load(f)


def load_gz_parts(parts):
    data = b''.join(p.read_bytes() for p in parts)
    return json.loads(gzip.decompress(data).decode()), sha_bytes(data)


def require_seq(s, label):
    s = (s or '').strip().upper()
    if not s or not set(s) <= AA20:
        raise ValueError(f'noncanonical sequence {label}')
    return s


class DSU:
    def __init__(self, n):
        self.p = list(range(n))

    def find(self, i):
        while self.p[i] != i:
            self.p[i] = self.p[self.p[i]]
            i = self.p[i]
        return i

    def union(self, a, b):
        a, b = self.find(a), self.find(b)
        if a != b:
            self.p[b] = a


def main():
    capri = load_json(CAPRI_MANIFEST)
    source = load_json(SOURCE_MANIFEST)
    hist = load_gz(HISTORY)
    post64, post64_bytes_sha = load_gz_parts(POST64_PARTS)
    future = load_gz(FUTURE18)
    dock = load_json(DOCKGROUND)

    if hist.get('sha256') != '507fbbb13640b3a474cf18384f0fb77aed99429130bd0103a460e021bae111f5':
        raise ValueError('historical catalog canonical hash changed')
    if post64.get('sha256') != '6ea050c2526f925a793e0f11b9262b41ab5c8c2cba6bbfe455c848cb5640fe3b':
        raise ValueError('post64 canonical hash changed')
    if future.get('sha256') != '1a1e1007dd03d52e9a2ccfcf9ad79dbed98fa15c05aed9f20452485fcefb896c':
        raise ValueError('future18 canonical hash changed')

    candidates = []
    for r in capri['records']:
        tchains = []
        bchains = []
        for ch in r['receptor_chains']:
            tchains.append({'chain': ch, 'sequence': require_seq(r['chains'][ch]['sequence'], f"CAPRI {r['target_id']} target {ch}")})
        for ch in r['ligand_chains']:
            bchains.append({'chain': ch, 'sequence': require_seq(r['chains'][ch]['sequence'], f"CAPRI {r['target_id']} binder {ch}")})
        candidates.append({
            'candidate_id': f"capri:{r['target_id']}",
            'source': 'CAPRI_Scoreset_v2022',
            'source_id': r['target_id'],
            'pdb_id': r['native_pdb'].lower(),
            'semantic_status': r['semantic_status'],
            'baseline_compatibility': r['baseline_compatibility'],
            'target_chains': tchains,
            'binder_chains': bchains,
            'source_notes': r.get('notes', []),
        })

    for r in source['sabdab2']['candidates']:
        candidates.append({
            'candidate_id': f"sabdab2:{r['source_id']}",
            'source': 'SAbDab2_live_snapshot',
            'source_id': r['source_id'],
            'pdb_id': r['pdb_id'].lower(),
            'semantic_status': 'SINGLE_DOMAIN_ANTIBODY_PROTEIN_SOURCE',
            'baseline_compatibility': 'CONDITIONAL',
            'target_chains': [{'chain': r['target_chain'], 'sequence': require_seq(r['target_sequence'], r['source_id'] + ':target')}],
            'binder_chains': [{'chain': r['binder_chain'], 'sequence': require_seq(r['binder_sequence'], r['source_id'] + ':binder')}],
            'release_date': r['release_date'],
            'resolution': r['resolution'],
        })

    anchor_sequences = defaultdict(set)
    anchor_pdbs = set()
    anchor_counts = defaultdict(int)

    def add_anchor(source_label, pdb_id, sequences):
        anchor_counts[source_label] += 1
        if pdb_id:
            anchor_pdbs.add(str(pdb_id).lower())
        for i, s in enumerate(sequences):
            s = require_seq(s, f'anchor {source_label}:{pdb_id}:{i}')
            anchor_sequences[s].add(f'{source_label}:{pdb_id}')

    for r in hist['records']:
        split = str(r.get('official_row', {}).get('split', 'unknown'))
        add_anchor('historical_' + split, r.get('pdb_id'), r['sequences'])
    for r in post64['payload']['records']:
        add_anchor('post64', r['pdb_id'], [r['target']['sequence'], r['binder']['sequence']])
    for r in future['payload']['records']:
        add_anchor('future18', r['pdb_id'], [r['target']['sequence'], r['binder']['sequence']])
    for comp in dock['clean_components']:
        for m in comp['members']:
            for p in m.get('direct_pdb_ids', []):
                anchor_pdbs.add(p.lower())
            add_anchor('dockground26', m['pdb_id'], [m['target_sequence'], m['binder_sequence']])

    unique_candidate_sequences = sorted({x['sequence'] for c in candidates for x in c['target_chains'] + c['binder_chains']})
    seq_component, candidate_pairwise = sequence_components_domain_aware(unique_candidate_sequences)
    aligner = PairwiseAligner(
        mode='local',
        substitution_matrix=substitution_matrices.load('BLOSUM62'),
        open_gap_score=-10,
        extend_gap_score=-0.5,
    )

    hits = {}
    checks = 0
    alignments = 0
    for idx, seq in enumerate(unique_candidate_sequences, 1):
        seqhits = []
        for aseq in sorted(anchor_sequences):
            checks += 1
            if min(len(seq), len(aseq)) / max(len(seq), len(aseq)) < 0.40:
                continue
            alignments += 1
            st = domain_aware_homology_stats(seq, aseq, aligner=aligner)
            if st:
                seqhits.append({
                    'anchor_sequence_sha256': sha_bytes(aseq.encode()),
                    'anchor_labels': sorted(anchor_sequences[aseq]),
                    **st,
                })
        hits[seq] = seqhits
        print(canon({'progress_sequence': idx, 'total_sequences': len(unique_candidate_sequences), 'hits': len(seqhits)}), flush=True)

    enriched = []
    for c in candidates:
        direct = [c['pdb_id']] if c['pdb_id'] in anchor_pdbs else []
        chain_rows = []
        any_hit = bool(direct)
        for role_key, role_name in [('target_chains', 'target'), ('binder_chains', 'binder')]:
            for x in c[role_key]:
                h = hits[x['sequence']]
                any_hit = any_hit or bool(h)
                chain_rows.append({
                    'role': role_name,
                    'chain': x['chain'],
                    'sequence_sha256': sha_bytes(x['sequence'].encode()),
                    'length': len(x['sequence']),
                    'candidate_sequence_component': seq_component[x['sequence']],
                    'anchor_hits': h,
                })
        enriched.append({
            **c,
            'direct_anchor_pdb_hits': direct,
            'chain_family_rows': chain_rows,
            'anchor_overlap': any_hit,
        })

    dsu = DSU(len(enriched))
    seen = {}
    for i, c in enumerate(enriched):
        for row in c['chain_family_rows']:
            key = row['candidate_sequence_component']
            if key in seen:
                dsu.union(i, seen[key])
            else:
                seen[key] = i

    groups = defaultdict(list)
    for i, c in enumerate(enriched):
        groups[dsu.find(i)].append(c)

    components = []
    for members in groups.values():
        members = sorted(members, key=lambda x: x['candidate_id'])
        comp_id = sha_bytes(canon([m['candidate_id'] for m in members]).encode())[:20]
        tainted = any(m['anchor_overlap'] for m in members)
        components.append({'component_id': comp_id, 'anchor_tainted': tainted, 'members': members})
    components.sort(key=lambda x: x['component_id'])

    clean = [c for c in components if not c['anchor_tainted']]
    tainted = [c for c in components if c['anchor_tainted']]
    clean_records = [m for c in clean for m in c['members']]
    source_counts = defaultdict(int)
    clean_source = defaultdict(int)
    semantic_clean = defaultdict(int)
    for c in enriched:
        source_counts[c['source']] += 1
    for c in clean_records:
        clean_source[c['source']] += 1
        semantic_clean[c['semantic_status']] += 1

    out = {
        'schema_version': 1,
        'date': '2026-10-06',
        'status': 'FAMILY_SCREEN_COMPLETE_SCORE_BLIND',
        'score_blind': True,
        'model_outputs_read': False,
        'novelty_claim': 'NONE',
        'homology_rule': {
            'matrix': 'BLOSUM62',
            'mode': 'local',
            'gap_open': -10.0,
            'gap_extension': -0.5,
            'whole_chain': {'identity_min': 0.30, 'bilateral_coverage_min': 0.80},
            'embedded_domain': {'identity_min': 0.40, 'aligned_residues_min': 40, 'shorter_coverage_min': 0.80, 'longer_coverage_min': 0.40},
            'complex_linkage': 'transitive through any target or binder chain family',
        },
        'input_hashes': {
            'capri_manifest_sha256': sha_file(CAPRI_MANIFEST),
            'source_manifest_sha256': sha_file(SOURCE_MANIFEST),
            'historical_catalog_file_sha256': sha_file(HISTORY),
            'historical_catalog_canonical_sha256': hist['sha256'],
            'post64_reconstructed_gzip_sha256': post64_bytes_sha,
            'post64_canonical_sha256': post64['sha256'],
            'future18_file_sha256': sha_file(FUTURE18),
            'future18_canonical_sha256': future['sha256'],
            'dockground26_family_components_sha256': sha_file(DOCKGROUND),
        },
        'anchor_counts': dict(anchor_counts),
        'unique_anchor_sequences': len(anchor_sequences),
        'anchor_pdb_ids': len(anchor_pdbs),
        'counts': {
            'candidate_records': len(enriched),
            'candidate_unique_sequences': len(unique_candidate_sequences),
            'candidate_sequence_pairwise_comparisons': candidate_pairwise,
            'candidate_anchor_pair_checks': checks,
            'candidate_anchor_alignments_run': alignments,
            'candidate_components': len(components),
            'anchor_tainted_components': len(tainted),
            'anchor_tainted_records': sum(len(c['members']) for c in tainted),
            'clean_components': len(clean),
            'clean_records': len(clean_records),
            'source_candidates': dict(source_counts),
            'clean_source_records': dict(clean_source),
            'clean_semantic_records': dict(semantic_clean),
        },
        'components': components,
        'guardrails': [
            'Historical validation/final records are exclusion anchors only; no model score is read.',
            'Any transitive candidate component touching any anchor is excluded in full.',
            'Family clearance does not establish pose eligibility, binding, or novelty.',
            'CAPRI semantic/mapping blocks remain in force after family screening.',
        ],
    }
    OUT.mkdir(parents=True, exist_ok=True)
    out['manifest_sha256_without_self_field'] = sha_bytes(canon(out).encode())
    (OUT / 'manifest.json').write_text(json.dumps(out, indent=2, sort_keys=True) + '\n')
    print(canon(out['counts']))


if __name__ == '__main__':
    main()
