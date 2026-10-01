"""Score-blind shorter-domain homology sensitivity for locked post-release data.

This does not alter the registered 64 records; hits are reported as a limit
on family independence and require a separately collected cohort to resolve.
"""
from collections import Counter
import hashlib
import json
from pathlib import Path
from Bio.Align import PairwiseAligner, substitution_matrices


def audit(root):
    root = Path(root)
    manifest = json.loads((root / 'independent_manifest_extended.json').read_text())
    old = json.loads((root / 'historical_exclusion_catalog.json').read_text())
    seqs = sorted({s for r in old['records'] for s in r['sequences']})
    aligner = PairwiseAligner(mode='local', substitution_matrix=substitution_matrices.load('BLOSUM62'),
                             open_gap_score=-10, extend_gap_score=-.5)
    hits = []
    tested = 0
    for r in manifest['payload']['records']:
        for role in ('target', 'binder'):
            a = r[role]['sequence']
            for b in seqs:
                tested += 1
                # Shorter-domain sensitivity: allow one chain to be embedded in
                # another, but retain 30% identity and substantial coverage.
                if min(len(a), len(b)) < 30 or min(len(a),len(b))/max(len(a),len(b)) < .4:
                    continue
                alignment = next(iter(aligner.align(a,b)),None)
                if alignment is None: continue
                aligned=matches=0
                for (a0,a1),(b0,b1) in zip(*alignment.aligned):
                    aligned += a1-a0
                    matches += sum(x==y for x,y in zip(a[a0:a1],b[b0:b1]))
                if (aligned/max(1,min(len(a),len(b))) >= .8 and
                    aligned/max(len(a),len(b)) >= .4 and
                    matches/max(1,aligned) >= .3):
                    hits.append({'example_id':r['example_id'],'role':role,
                                 'historical_sequence_sha256':hashlib.sha256(b.encode()).hexdigest(),
                                 'identity':matches/aligned,
                                 'shorter_coverage':aligned/min(len(a),len(b)),
                                 'longer_coverage':aligned/max(len(a),len(b)),
                                 'new_length':len(a),'historical_length':len(b)})
        print(r['example_id'],len(hits),flush=True)
    return {'schema':1,'manifest_sha256':manifest['sha256'],
            'historical_catalog_sha256':old['sha256'],
            'method':'BLOSUM62 local; gap open -10, extend -0.5; >=30% identity; >=80% shorter and >=40% longer coverage',
            'comparisons':tested,'hit_family_count':len(set(x['example_id'] for x in hits)),
            'hits':hits}


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('root');p.add_argument('output')
    a=p.parse_args();Path(a.output).write_text(json.dumps(audit(a.root),sort_keys=True,separators=(',',':'))+'\n')
