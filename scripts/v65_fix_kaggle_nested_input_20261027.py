import pathlib,json,zipfile,hashlib
b=pathlib.Path("/mnt/d/V65_Kaggle_Pilot_20261027")
p=b/"kaggle_train_kernel/v65_pilot.ipynb"
n=json.loads(p.read_text())
zipfile_path=b/"kaggle_fit_dataset/v65_fit_assets.zip"
allowed={}
with zipfile.ZipFile(zipfile_path) as z:
 for i in z.infolist():
  if i.is_dir():continue
  h=hashlib.sha256()
  with z.open(i) as stream:
   for blob in iter(lambda:stream.read(1024*1024),b""):h.update(blob)
  allowed[i.filename]=(i.file_size,h.hexdigest())
gate="""import pathlib,hashlib,zipfile,os,sys,shutil
root=pathlib.Path('/kaggle/input').resolve(strict=True)
approved="""+repr(allowed)+"""
archive_hash='19d938d1db58d6472001acb7b795e62c29764de7899bb6dab0bea7b1b41765d7'
def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as s:
        for block in iter(lambda:s.read(1024*1024),b''):
            h.update(block)
    return h.hexdigest()
files={p.resolve() for p in root.rglob('*') if p.is_file()}
# Kaggle may present approved dataset below /kaggle/input/datasets/owner/slug.
# Never authorize an extra mounted file regardless of directory nesting.
fit_candidates=[p for p in files if p.name=='fit_fouratom.pt']
zip_candidates=[p for p in files if p.name=='v65_fit_assets.zip']
if len(fit_candidates)==1 and len(zip_candidates)==0:
    mount=fit_candidates[0].parent
    expected={ (mount/name).resolve() for name in approved }
    if files!=expected:
        raise RuntimeError('TRAIN_ONLY_FILES_VIOLATION unapproved='+
              repr(sorted(str(p.relative_to(root)) for p in files-expected))+
              ' missing='+repr(sorted(str(p.relative_to(root)) for p in expected-files)))
    for name,(length,checksum) in approved.items():
        f=mount/name
        if not f.is_file() or f.stat().st_size!=length or sha(f)!=checksum:
            raise RuntimeError('TRAIN_ASSET_SHA_VIOLATION '+name)
    dest=pathlib.Path('/kaggle/working/v65assets')
    shutil.copytree(mount,dest,dirs_exist_ok=True)
elif len(zip_candidates)==1 and not fit_candidates:
    archive=zip_candidates[0]
    if files!={archive} or sha(archive)!=archive_hash:
        raise RuntimeError('TRAIN_ONLY_ZIP_VIOLATION')
    dest=pathlib.Path('/kaggle/working/v65assets')
    dest.mkdir(exist_ok=True,parents=True)
    with zipfile.ZipFile(archive) as z:
        if set(z.namelist())!=set(approved):raise RuntimeError('TRAIN_ZIP_MEMBERS')
        z.extractall(dest)
else:
    raise RuntimeError('TRAINING HALTED: missing/duplicate FIT package or unexpected Kaggle input')
if any(word in pathlib.PurePosixPath(name).parts for name in approved
       for word in ('test','validation','sealed')):
    raise RuntimeError('Disallowed material in approved FIT files')
print('V65 FIT-ONLY MOUNT VERIFIED: approved files, SHA256 pinned, no validation/test',flush=True)
"""
n["cells"][1]["source"]=gate.splitlines(keepends=True)
for i,c in enumerate(n["cells"]):c["id"]="v65-"+str(i)
p.write_text(json.dumps(n,indent=1))
meta=b/"kaggle_train_kernel/kernel-metadata.json"
j=json.loads(meta.read_text())
j["id"]="deveshwarnaskar/v65-vhh-structural-recovery-one-hour-blinded-pilot"
meta.write_text(json.dumps(j,indent=2)+"\n")
print("NOTEBOOK_PATCHED",len(allowed),"ALLOWLIST_SOURCES",len(gate))

