"""Post hoc sensitivity across the 59 domain-screened and 18 future families.

This is descriptive and never used for model selection. The earlier 64 and
later 18 had different curation screens and were already scored separately.
"""
import argparse
import json
import random
import statistics
from pathlib import Path

DROP={'rcsb_10VB','rcsb_8SE7','rcsb_8VSR','rcsb_9H1N','rcsb_9W3A'}
ARMS=('intra_wide','intra_source_cycle_175','sequence_wide','pose_wide')

def render(old_path,new_path):
    old=json.loads(Path(old_path).read_text());new=json.loads(Path(new_path).read_text())
    assert old['independent_manifest_sha256']=='6ea050c2526f925a793e0f11b9262b41ab5c8c2cba6bbfe455c848cb5640fe3b'
    assert new['independent_manifest_sha256']=='1a1e1007dd03d52e9a2ccfcf9ad79dbed98fa15c05aed9f20452485fcefb896c'
    ids_old={r['example_id'] for r in old['baseline']['rows']};ids_new={r['example_id'] for r in new['baseline']['rows']}
    assert len(ids_old)==64 and DROP<=ids_old and len(ids_new)==18 and not ids_old&ids_new
    by_id={}
    for d,allowed in ((old,ids_old-DROP),(new,ids_new)):
        base={r['example_id']:r for r in d['baseline']['rows']}
        for arm in ARMS:
            maps=[{r['example_id']:r for r in run['rows']} for run in d['arms'][arm]]
            assert len(maps)==3 and all(set(m)==set(base) for m in maps)
        for key in allowed:
            r=base[key]
            assert key not in by_id and r['n_masked']>0
            by_id[key]={'baseline':r['nll'],'family':r['family']}
            for arm in ARMS:
                marks=[next(x for x in run['rows'] if x['example_id']==key) for run in d['arms'][arm]]
                assert all((x['family'],x['positions'],x['n_masked'])==(r['family'],r['positions'],r['n_masked']) for x in marks)
                by_id[key][arm]=sum(x['nll'] for x in marks)/3
    assert len(by_id)==77 and len({r['family'] for r in by_id.values()})==77
    def interval(left,right):
        vals=[r[left]-r[right] for _,r in sorted(by_id.items())]
        rng=random.Random(2026);boot=sorted(sum(vals[rng.randrange(77)] for _ in vals)/77 for _ in range(2000))
        return statistics.mean(vals),boot[49],boot[1949]
    lines=['# Post hoc 77-family sensitivity','',
           'This combines the 59-family shorter-domain sensitivity from the original 64 with all 18 locked future families. The two curation protocols differ. It is a descriptive check performed after both results were known, not a new preregistered experiment or a basis for model selection.',
           '', 'Three seeds were averaged per family. A seeded 2,000-resample percentile bootstrap resampled 77 families; endpoints use sorted indices 49 and 1949. Negative means lower NLL for the left arm.',
           '', '| Paired contrast | Δ family macro NLL | 95% family interval |',
           '|---|---:|---:|']
    for left,right in [(a,'baseline') for a in ARMS]+[('intra_wide','intra_source_cycle_175'),('pose_wide','sequence_wide')]:
        d,lo,hi=interval(left,right)
        lines.append(f'| {left} minus {right} | {d:+.6f} | [{lo:+.6f}, {hi:+.6f}] |')
    lines+=['','The pooled sensitivity cannot establish a native fold or target pose mechanism. The 18-family score pass missed its requested 24-family target, and masked reconstruction does not test physical pose discrimination.','']
    return '\n'.join(lines)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('old');p.add_argument('new');p.add_argument('output')
    a=p.parse_args();Path(a.output).write_text(render(a.old,a.new))
