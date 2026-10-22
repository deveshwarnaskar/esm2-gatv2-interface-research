"""Download public pre-existing ModelArchive coordinates; no new structure prediction."""
import requests,json,hashlib
from pathlib import Path
root=Path('/mnt/d/V49_Source_Validation_20261022')
folder=root/'data/external/modelarchive_jun_20261022';folder.mkdir(parents=True,exist_ok=True)
for name,ident in {'ATF3':'ma-t3vr3-242','BATF2':'ma-t3vr3-243','JDP2':'ma-t3vr3-244','BATF3':'ma-t3vr3-245'}.items():
 url=f'https://www.modelarchive.org/api/projects/{ident}/files/{ident}.cif'
 try:
  r=requests.get(url,timeout=20);r.raise_for_status()
  if not r.content.lstrip().startswith(b'data_'):raise ValueError('response is not an mmCIF coordinate file')
  p=folder/f'{ident}.cif';p.write_bytes(r.content)
  print(json.dumps(dict(partner=name,source=url,bytes=len(r.content),sha256=hashlib.sha256(r.content).hexdigest(),path=str(p))),flush=True)
 except Exception as e: print(json.dumps(dict(partner=name,status='download_failed',error=str(e))),flush=True)
