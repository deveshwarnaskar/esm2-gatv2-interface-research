"""Download and integrity-check original LM-Design structural encoder checkpoint.

No pretrained weights bundled in Git. No model licenses bypassed. Public Zenodo.
"""
from __future__ import annotations
import argparse, hashlib, json, zipfile
from pathlib import Path
from urllib.request import urlopen

URL="https://zenodo.org/api/records/10046338/files/protein_mpnn_cmlm.zip/content"
EXPECTED_MD5="ce6b55d78450fb022d3174993ae5bdef"


def digest(path):
    h=hashlib.md5()
    with open(path,"rb") as f:
        while True:
            b=f.read(1024*1024)
            if not b:break
            h.update(b)
    return h.hexdigest()


def run(destination):
    destination.mkdir(parents=True,exist_ok=True)
    package=destination/"protein_mpnn_cmlm.zip"
    if not package.exists():
        tmp=destination/"protein_mpnn_cmlm.zip.part"
        if tmp.exists():
            raise RuntimeError("Previous interrupted download exists; inspect before retrying")
        try:
            with urlopen(URL,timeout=60) as stream, tmp.open("wb") as f:
                while True:
                    data=stream.read(2*1024*1024)
                    if not data:break
                    f.write(data)
            tmp.rename(package)
        finally:
            if tmp.exists():
                tmp.unlink()
    md5=digest(package)
    if md5 != EXPECTED_MD5:
        raise RuntimeError("Zenodo checksum mismatch, refusing to extract")
    with zipfile.ZipFile(package) as z:
        if z.testzip() is not None:
            raise RuntimeError("Corrupt checkpoint archive")
        names=z.namelist()
        if "protein_mpnn_cmlm/checkpoints/best.ckpt" not in names:
            raise RuntimeError("Original published checkpoint not found")
        for name in names:
            path=(destination/name).resolve()
            if not path.is_relative_to(destination.resolve()):
                raise RuntimeError("Unsafe ZIP member")
        z.extractall(destination)
    ckpt=destination/"protein_mpnn_cmlm/checkpoints/best.ckpt"
    out={"source":URL,"published_zip_md5":md5,"checkpoint":str(ckpt),
         "checkpoint_bytes":ckpt.stat().st_size,
         "status":"ORIGINAL_ZENODO_CHECKPOINT_INTEGRITY_PASS"}
    (destination/"v60_cmlm_integrity.json").write_text(
        json.dumps(out,indent=2)+"\n")
    print(json.dumps(out))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--directory",type=Path,required=True)
    args=p.parse_args()
    run(args.directory)
