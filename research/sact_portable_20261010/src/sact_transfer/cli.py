from __future__ import annotations
import argparse,json
from pathlib import Path
from .pipeline import predict

def main():
    ap=argparse.ArgumentParser(description='Research transfer; no validated de-novo binder success claim')
    ap.add_argument('--input',type=Path,required=True)
    ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args()
    if args.output.exists():ap.error('Output exists; choose a new output path to preserve results')
    try:
        payload=json.loads(args.input.read_text())
        result=predict(payload)
    except (ValueError,TypeError,KeyError,OSError) as e:ap.error(str(e))
    args.output.parent.mkdir(parents=True,exist_ok=True)
    with args.output.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(f'Research output saved: {args.output}')

if __name__=='__main__':main()
