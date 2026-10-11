#!/usr/bin/env python3
from __future__ import annotations
import argparse, hashlib, json
from pathlib import Path
import openpyxl

def sha(p: Path):
    h=hashlib.sha256();
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''): h.update(b)
    return h.hexdigest()

def probe(p: Path):
    wb=openpyxl.load_workbook(p, read_only=True, data_only=True)
    sheets=[]
    for ws in wb.worksheets:
        rows=[]
        for r in range(1,min(ws.max_row,12)+1):
            vals=[]
            for c in range(1,min(ws.max_column,120)+1):
                v=ws.cell(r,c).value
                # Header probe only: retain strings, redact all numeric values.
                vals.append(str(v)[:180] if isinstance(v,str) else ('<NUM>' if isinstance(v,(int,float)) else None))
            rows.append({'row':r,'cells':vals})
        sheets.append({'title':ws.title,'max_row':ws.max_row,'max_column':ws.max_column,'top_rows_redacted_numeric':rows})
    return {'file':p.name,'sha256':sha(p),'sheet_names':wb.sheetnames,'sheets':sheets}

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--data3',required=True); ap.add_argument('--data4',required=True); ap.add_argument('--output',required=True); a=ap.parse_args()
    d={'status':'CYCLIN_HEADER_PROBE_COMPLETE','outcome_blind':True,'score_magnitudes_emitted':False,'files':[probe(Path(a.data3)),probe(Path(a.data4))]}
    out=Path(a.output); out.parent.mkdir(parents=True,exist_ok=True); out.write_text(json.dumps(d,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'status':d['status'],'files':[{'file':f['file'],'sha256':f['sha256'],'sheet_names':f['sheet_names']} for f in d['files']]},indent=2))
if __name__=='__main__': main()
