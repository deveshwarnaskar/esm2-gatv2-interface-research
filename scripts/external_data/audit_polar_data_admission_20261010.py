"""Header/identity-only admission audit; deliberately never reads outcome values."""
import argparse
import hashlib
import json
import tarfile
from pathlib import Path

p=argparse.ArgumentParser()
p.add_argument('--archive',type=Path,required=True)
p.add_argument('--analysis-archive',type=Path,required=True)
p.add_argument('--output',type=Path,required=True)
args=p.parse_args()
targets=['IL7Ra','CD3d','TGFb']
selected={}
with tarfile.open(args.archive,'r:gz') as tf:
    for m in tf:
        if not m.isfile(): continue
        t=next((t for t in targets if m.name.endswith('/'+t+'_ssm.sc_correlation.sc')),None)
        if t is None: continue
        f=tf.extractfile(m)
        header=f.readline().decode().split()
        parent_i=header.index('ssm_parent'); position_i=header.index('ssm_seqpos')
        parents=set();positions=set();rows=0
        for line in f:
            fields=line.decode().split()
            if len(fields)!=len(header): raise ValueError('Malformed row in '+m.name)
            rows+=1;parents.add(fields[parent_i]);positions.add(fields[position_i])
        selected[t]={'member':m.name,'columns':header,'rows':rows,'unique_parent_count':len(parents),'unique_sequence_position_count':len(positions),
            'released_polar_atom_count_present':'buried_unsatisfied_polar_atoms' in header,
            'released_CMS_present':'contact_molecular_surface' in header,
            'interpretation':'ssm identities and experimental effect bounds exist; sc_sasa is not substituted for contact molecular surface'}
sha={}
for key,archive in [('experimental',args.archive),('computational',args.analysis_archive)]:
    h=hashlib.sha256()
    with archive.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    sha[key]={'bytes':archive.stat().st_size,'sha256':h.hexdigest()}
result={
    'status':'BLOCKED_REQUIRED_MECHANISM_FIELDS',
    'novelty_claim':'NONE','biological_gate_executed':False,
    'mechanism_failed':False,'mechanism_passed':False,
    'candidate_model_trained':False,'protected_data_opened':False,
    'source_archives':sha,'development_schema':selected,
    'missing':['Per-mutant and per-parent documented buried-unsatisfied-polar atom count','Per-mutant and per-parent matched contact molecular surface'],
    'additional_evidence':'Computational analysis archive README says purely in silico experiments; its figure score tables do not establish matched experimental mutant polar measurements.',
    'large_structure_archive_HEAD_bytes':68158803587,
    'stop_reason':'Exact frozen gate cannot be calculated from the inspected small releases. Requires further source acquisition and version-pinned rescoring; no surrogate substitution or outcome-dependent threshold relaxation.',
    'limits':['This is a schema/admission result, not a rejection of polar chemistry.','Does not assert that no required data exists anywhere in the full release.','No measured binding values were used to choose the development cohort or calculate performance.']
}
args.output.parent.mkdir(parents=True,exist_ok=True)
args.output.write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({'status':result['status'],'source_archives':sha,'development_counts':{t:{k:v for k,v in s.items() if k in ['rows','unique_parent_count','unique_sequence_position_count']} for t,s in selected.items()}},indent=2))
