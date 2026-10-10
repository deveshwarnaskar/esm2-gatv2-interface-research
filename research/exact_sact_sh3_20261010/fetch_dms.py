import concurrent.futures,urllib.request,pathlib,hashlib,json
TARGETS=['Aim21','Arc18','Bbc1','Bzz1','Lsb3','Osh2','Pan1','Srv2']
ROOT=pathlib.Path(__file__).parent
PIN='f6fbf472f0a23708d8771f00e1d1e17a5247107a'
def fetch(t):
 name=t+'_MYO3_Myo3.dat';url=f'https://raw.githubusercontent.com/Landrylab/Dibyachintan_et_al_2024/{PIN}/datasets/dms_functional_score/{name}'
 b=urllib.request.urlopen(url,timeout=30).read();(ROOT/name).write_bytes(b)
 return {'partner':t,'file':name,'url':url,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'git_blob_sha':hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()}
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:rows=list(pool.map(fetch,TARGETS))
(ROOT/'download_hashes.json').write_text(json.dumps(rows,indent=2)+'\n')
print(json.dumps(rows,indent=2))
