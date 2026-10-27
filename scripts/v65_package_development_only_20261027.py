"""Create 100%-allowlisted Kaggle development archives.

Invariants:
 - Never access any path under the sealed test vault.
 - Training and validation are packaged separately.
 - Each .cif explicitly appears in that partition's frozen manifest.
 - Exact files and sha256 recorded for audit.
 - TRAIN package cannot contain validation metadata or files.
 - No broad directory/archive/glob uploads from V65 root.
"""
import csv,hashlib,json,pathlib,zipfile
BASE=pathlib.Path("/mnt/d/V65_SAbDab2_20261027")
OUT=pathlib.Path("/mnt/d/V65_Kaggle_Pilot_20261027")
OUT.mkdir(exist_ok=True)
specs={
 "fit":{"root":BASE/"fit_data_private","metadata":"fit_metadata.csv","archive":"kaggle_fit_only.zip"},
 "validation":{"root":BASE/"_isolated_validation_not_train","metadata":"validation_metadata.csv","archive":"kaggle_validation_only.zip"},
}
namesets={}
report={"status":"LOCAL_KAGGLE_DEVELOPMENT_ONLY_BUNDLES","test_archive_accessed":False,"test_material_uploaded":False,"sets":{}}
for label,s in specs.items():
 root=s["root"]
 with (root/s["metadata"]).open(encoding="utf-8",newline="") as f:
  rows=list(csv.DictReader(f))
 names=[r["cif_file"] for r in rows]
 if len(set(names))!=len(rows):raise ValueError("Duplicate structure in "+label)
 namesets[label]=set(names)
 for nm in names:
  if pathlib.Path(nm).name!=nm or not nm.endswith(".cif"):
   raise ValueError("Dangerous CIF name")
  if not (root/"structures"/nm).is_file():raise FileNotFoundError(nm)
 if len(list((root/"structures").glob("*.cif")))!=len(names):
  raise ValueError("Directory has extra/unreferenced structures")
 target=OUT/s["archive"]
 if target.exists():raise FileExistsError("Would overwrite already packaged archive "+str(target))
 with zipfile.ZipFile(target,"x",compression=zipfile.ZIP_DEFLATED,compresslevel=4,allowZip64=True) as z:
  z.write(root/s["metadata"],"metadata.csv")
  for nm in sorted(names):
   z.write(root/"structures"/nm,"structures/"+nm)
 with zipfile.ZipFile(target) as z:
  expected={"metadata.csv"}|{"structures/"+n for n in names}
  if set(z.namelist())!=expected:
   raise AssertionError("Unexpected archive members")
  bad=z.testzip()
  if bad is not None:raise RuntimeError("ZIP corruption: "+bad)
 sha=hashlib.sha256(target.read_bytes()).hexdigest()
 report["sets"][label]={"count":len(names),"archive_filename":target.name,
                        "bytes":target.stat().st_size,"sha256":sha,"verified_members":True}
 print(label.upper(),"COUNT",len(names),"BYTES",target.stat().st_size,"SHA256",sha,flush=True)
if namesets["fit"]&namesets["validation"]:raise ValueError("Cross-partition CIF overlap")
report["fit_validation_filename_disjoint"]=True
manifest=OUT/"development_packages_manifest.json"
manifest.write_text(json.dumps(report,indent=2)+"\n")
print("DONE",manifest,flush=True)

