"""V65 Kaggle TRAIN notebook mount gate: fail closed.

Only the separately approved FIT package can be available. VALIDATION is
purposefully excluded from the TRAIN notebook's mounted inputs and should be
attached only to a different validation job. TEST is never uploaded/mounted.

Run before *any* training imports/data reads, and keep its call in notebooks.
"""
from __future__ import annotations
import argparse,hashlib,pathlib,sys,zipfile

FIT_SHA256="9d9102fc464eaf603e9107ea31cbc8b075d1622c12bf3cf5692fd9d1d8cf074f"
FIT_ARCHIVE_NAME="kaggle_fit_only.zip"

def enforce_fit_only(input_root: pathlib.Path, package_directory: pathlib.Path)->None:
    input_root=input_root.resolve(strict=True)
    package_directory=package_directory.resolve(strict=True)
    if package_directory.parent != input_root:
        raise RuntimeError("Unapproved path: FIT input must be a direct child of Kaggle /input")
    if not package_directory.is_dir():
        raise RuntimeError("FIT input mount absent")
    mounts=[p for p in input_root.iterdir()]
    if len(mounts)!=1 or mounts[0].resolve()!=package_directory:
        raise RuntimeError("TRAINING HALTED: extra Kaggle input found. Only FIT mount is permitted.")
    files=list(package_directory.iterdir())
    if len(files)!=1 or files[0].name!=FIT_ARCHIVE_NAME or not files[0].is_file():
        raise RuntimeError("TRAINING HALTED: FIT input doesn't match approved package shape.")
    archive=files[0]
    h=hashlib.sha256()
    with archive.open("rb") as file:
        for data in iter(lambda:file.read(4*1024*1024),b""):
            h.update(data)
    if h.hexdigest()!=FIT_SHA256:
        raise RuntimeError("TRAINING HALTED: FIT package checksum differs from frozen approved archive.")
    with zipfile.ZipFile(archive) as z:
        allmembers=z.namelist()
        if len(allmembers)!=936 or allmembers.count("metadata.csv")!=1:
            raise RuntimeError("FIT structure count incorrect or metadata missing.")
        if sum(s.startswith("structures/") and s.endswith(".cif") for s in allmembers)!=935:
            raise RuntimeError("FIT files incorrect.")
        if any(not (s=="metadata.csv" or (s.startswith("structures/") and s.endswith(".cif")))
               for s in allmembers):
            raise RuntimeError("Unexpected package member.")
        if z.testzip() is not None:
            raise RuntimeError("FIT zip is corrupt.")
    print("FIT-ONLY GATE PASSED: one approved mount, 935 structures, SHA256 verified.",flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--input-root",type=pathlib.Path,default=pathlib.Path("/kaggle/input"))
    p.add_argument("--fit-mount",type=pathlib.Path,required=True)
    a=p.parse_args()
    enforce_fit_only(a.input_root,a.fit_mount)

