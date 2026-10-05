"""Score-blind inventory of unused PINDER-Train candidates for a new cohort.

Metadata and exact official keys only; this does not certify family separation.
Full sequence/domain, source and coordinate screens must follow before scoring.
"""
import hashlib
import json
from pathlib import Path
import pyarrow.parquet as pq
import pyarrow.compute as pc
from interface_esm.data.cohort import COLUMNS, INDEX_SHA, METADATA_SHA, row_keys
from interface_esm.data.dataset import digest, canonical_json

def run(index_path,metadata_path,history_path,future_path,output):
    index_path=Path(index_path);metadata_path=Path(metadata_path)
    assert hashlib.sha256(index_path.read_bytes()).hexdigest()==INDEX_SHA
    assert hashlib.sha256(metadata_path.read_bytes()).hexdigest()==METADATA_SHA
    history=json.loads(Path(history_path).read_text())
    future=json.loads(Path(future_path).read_text())
    assert len(history['records'])==508 and len(future['payload']['records'])==18
    blocked=set().union(*(row_keys(r['official_row']) for r in history['records']))
    blocked_pdb={r['pdb_id'].lower() for r in history['records']}
    blocked_pdb.update(r['pdb_id'].lower() for r in future['payload']['records'])
    blocked_uniprot={r['official_row'][k] for r in history['records']
                     for k in ('uniprot_R','uniprot_L') if r['official_row'].get(k)}
    lengths=pq.read_table(metadata_path,columns=['id','length_resolved_1','length_resolved_2'])
    a,b=lengths['length_resolved_1'],lengths['length_resolved_2']
    valid=pc.and_(pc.and_(pc.greater_equal(a,30),pc.less_equal(a,256)),
                  pc.and_(pc.greater_equal(b,30),pc.less_equal(b,256)))
    valid=pc.and_(valid,pc.less_equal(pc.add(a,b),384))
    eligible=set(lengths.filter(valid)['id'].to_pylist())
    counts={'all_train':0,'length_eligible':0,'official_disjoint':0,'uniprot_disjoint':0}
    rows=[]
    for batch in pq.ParquetFile(index_path).iter_batches(batch_size=8192,columns=COLUMNS):
        for r in batch.to_pylist():
            if r['split']!='train':continue
            counts['all_train']+=1
            if r['id'] not in eligible:continue
            counts['length_eligible']+=1
            keys=row_keys(r)
            if not any(k=='pdb' for k,_ in keys) or not any(k=='interface' for k,_ in keys):continue
            if keys&blocked or r['pdb_id'].lower() in blocked_pdb:continue
            if r['uniprot_R']==r['uniprot_L']:continue
            counts['official_disjoint']+=1
            if r['uniprot_R'] in blocked_uniprot or r['uniprot_L'] in blocked_uniprot:continue
            counts['uniprot_disjoint']+=1
            rows.append(r)
    rows.sort(key=lambda r:(digest(['unused-pinder-train-v1',r['id']]),r['id']))
    selected=rows[:400]
    output_doc={'schema':1,'score_blind':True,'index_sha256':INDEX_SHA,
        'metadata_sha256':METADATA_SHA,'historical_sha256':history['sha256'],
        'future_manifest_sha256':future['sha256'],'counts':counts,
        'sample_size':len(selected),'selection':'first 400 by fixed SHA256 ID rank after metadata exclusion',
        'candidate_rows':selected,
        'limitations':['official cluster and UniProt exclusion only','sequence/domain and all-atom verification pending']}
    output_doc['sha256']=digest(output_doc)
    Path(output).write_text(canonical_json(output_doc)+'\n')
    print(counts,'sample',len(selected),output_doc['sha256'],flush=True)

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    for name in ('index','metadata','history','future','output'):p.add_argument(name)
    a=p.parse_args();run(a.index,a.metadata,a.history,a.future,a.output)
