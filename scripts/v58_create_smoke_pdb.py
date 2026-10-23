"""Export one *historical TRAIN* manifest structure to PDB for CLI testing.

This is a mechanical file-format roundtrip of existing training-source data,
not a newly designed or biologically validated protein complex.
"""
import argparse, json
from pathlib import Path
from Bio.SeqUtils import seq3

def run(args):
    doc=json.loads(args.manifest.read_text(encoding="utf-8"))
    row=next(r for r in doc["payload"]["records"] if r["split"]=="train")
    lines=[];serial=1
    for source,chain in (("target","A"),("binder","B")):
        item=row[source]
        if not all(all(a) for a in item["atom_mask"]):
            raise ValueError("PDB smoke requires complete backbone")
        for i,(aa,backbone) in enumerate(zip(item["sequence"],item["backbone"]),1):
            res=seq3(aa).upper()
            for aname,coord in zip((" N  "," CA "," C  "),backbone):
                x,y,z=coord
                atom=aname.strip()
                lines.append(
                    f"ATOM  {serial:5d} {aname} {res:>3s} {chain}{i:4d}    "
                    f"{x:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{20.0:6.2f}"
                    f"          {atom[0]:>2s}"
                )
                serial+=1
        lines.append("TER")
    lines.append("END")
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text("\n".join(lines)+"\n")
    print(json.dumps({"example_id":row["example_id"],"train_only":True,
                      "target_length":len(row["target"]["sequence"]),
                      "binder_length":len(row["binder"]["sequence"]),
                      "output":str(args.out)}))

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--manifest",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    run(p.parse_args())
