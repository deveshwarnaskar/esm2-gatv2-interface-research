#!/usr/bin/env python3
from __future__ import annotations
import argparse, hashlib, json
from pathlib import Path

EXPECTED=['22xc','7n3t','7zrv','8sk7','9dis','9dnn','9hac','9had','9s83']

def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def main():
    p=argparse.ArgumentParser();p.add_argument('artifacts');p.add_argument('output');a=p.parse_args()
    root=Path(a.artifacts); audits={}
    for f in root.rglob('*_audit.json'):
        d=json.loads(f.read_text()); pid=str(d.get('pdb_id','')).lower()
        if pid in EXPECTED:
            if pid in audits: raise ValueError(f'duplicate audit for {pid}')
            audits[pid]=(f,d)
    missing=sorted(set(EXPECTED)-set(audits))
    rows=[]
    for pid in EXPECTED:
        if pid not in audits: continue
        f,d=audits[pid]
        if d.get('model_outputs_read') is not False or d.get('score_blind') is not True: raise ValueError(f'guardrail failure {pid}')
        if d.get('g0_contacted_design_positions')!=0: raise ValueError(f'G0 contact failure {pid}')
        passed=bool(d.get('primary_pose_file')) and int(d.get('eligible_count',0))>0
        rows.append({'pdb_id':pid,'family_id':d['family_id'],'audit_path':str(f),'audit_sha256':sha(f),'candidate_count':d.get('candidate_count'),'eligible_count':d.get('eligible_count'),'primary_pose_file':d.get('primary_pose_file'),'primary_pose_serial':d.get('primary_pose_serial'),'passed':passed})
    passing=[r for r in rows if r['passed']]
    fams=sorted({r['family_id'] for r in passing})
    if len(fams)!=len(passing): raise ValueError('passing representatives unexpectedly share a family')
    status='V5_POSE_GATE_PASS' if not missing and len(passing)>=5 else ('V5_POSE_GATE_INCOMPLETE' if missing else 'V5_POSE_GATE_FAIL_LT5_FAMILIES')
    dev=fams[:2] if status=='V5_POSE_GATE_PASS' else []
    confirm=fams[2:] if status=='V5_POSE_GATE_PASS' else []
    result={'schema_version':1,'status':status,'score_blind':True,'model_outputs_read':False,'novelty_claim':'NONE','expected_representatives':EXPECTED,'missing_representatives':missing,'passing_family_count':len(passing),'minimum_passing_families':5,'development_family_ids':dev,'confirmation_family_ids':confirm,'rows':rows,'guardrails':['Primary pose is the lowest eligible LightDock serial under the frozen per-family audit.','Development/confirmation split is deterministic by sorted family hash only after pose eligibility.','No ProteinMPNN/LigandMPNN/successor score enters pose selection or split.']}
    out=Path(a.output);out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(result,sort_keys=True,indent=2)+'\n')
    print(json.dumps({'status':status,'passing_family_count':len(passing),'missing':missing,'development_family_ids':dev,'confirmation_family_ids':confirm},sort_keys=True))
if __name__=='__main__':main()
