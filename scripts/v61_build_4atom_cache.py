"""Download and validate the original full-backbone PINDER structure inputs.

Builds aligned N/CA/C/O arrays from the *original* source files.
Refuses examples with unresolved atoms or coordinate/sequence mismatches.
Preserves source-derived TRAIN -> development split, sealed test untouched.
"""
from __future__ import annotations
import argparse, hashlib, json, urllib.request, time, collections
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import torch
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1


def read_pdb(path):
    structure=PDBParser(QUIET=True).get_structure("p",str(path))
    model=next(structure.get_models())
    output=[]
    for chain in model:
        residues=[r for r in chain if r.id[0]==" "]
        amino=[]
        four=[]
        three=[]
        problems=[]
        for r in residues:
            aa=seq1(r.resname,custom_map={"UNK":"X"}).upper()
            if aa not in "ACDEFGHIKLMNPQRSTVWY":
                continue
            if not all(x in r for x in ("N","CA","C")):
                continue
            amino.append(aa)
            three.append([r[x].get_coord().tolist() for x in ("N","CA","C")])
            if all(x in r for x in ("N","CA","C","O")):
                four.append([r[x].get_coord().tolist() for x in ("N","CA","C","O")])
            else:
                problems.append((r.id,"O missing"))
        if amino:output.append(dict(chain=chain.id,sequence="".join(amino),
                                    three=torch.tensor(three),
                                    four=torch.tensor(four) if len(four)==len(amino) else None,
                                    problems=problems))
    return output


def get_url(url,cache_dir):
    name=url.rsplit("/",1)[-1]
    if not name.endswith(".pdb"):raise ValueError("Unexpected source URL")
    path=cache_dir/name
    if path.exists() and path.stat().st_size>256:return path
    tmp=cache_dir/(name+".tmp")
    try:
        req=urllib.request.Request(url,headers={"User-Agent":"CIGAT-ESM2-research-source-check/1.0"})
        with urllib.request.urlopen(req,timeout=35) as stream, tmp.open("wb") as dest:
            while True:
                b=stream.read(256*1024)
                if not b:break
                dest.write(b)
        if tmp.stat().st_size<256:raise ValueError("Response too small for PDB")
        tmp.replace(path)
        return path
    finally:
        if tmp.exists():tmp.unlink()


def match(row,source_parts):
    for key in ("target","binder"):
        native=row[key]
        sequence=native["sequence"]
        candidates=[c for struct in source_parts for c in struct if c["sequence"]==sequence]
        if len(candidates)!=1:
            raise ValueError(f"{key} sequence matching count {len(candidates)}")
        found=candidates[0]
        if found["four"] is None:
            raise ValueError(f"{key} original PDB missing oxygen for {len(found['problems'])} residues")
        compare=torch.tensor(native["backbone"],dtype=torch.float32)
        if compare.shape!=found["three"].shape:
            raise ValueError(f"{key} atom sequence length mismatch")
        distance=(compare-found["three"]).abs().max().item()
        if distance>.015:
            raise ValueError(f"{key} N/CA/C mismatch {distance:.4f} Å")
        yield key,found["four"].clone()


def run(args):
    t=time.monotonic()
    manifest=json.loads(args.manifest.read_text())
    rows=[r for r in manifest["payload"]["records"] if r["split"] in ("train","val")]
    if not rows:raise ValueError("Empty source-only train/dev manifest")
    urls={url for row in rows for url in row["provenance"]["pdb_urls"]}
    args.cache_dir.mkdir(parents=True,exist_ok=True)
    failures={}
    paths={}
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures={pool.submit(get_url,url,args.cache_dir):url for url in urls}
        for i,f in enumerate(as_completed(futures),1):
            url=futures[f]
            try:paths[url]=f.result()
            except Exception as exc:failures[url]=str(exc)
            if i%100==0:print(json.dumps({"downloaded":len(paths),"failed_urls":len(failures),
                "total_urls":len(urls),"seconds":round(time.monotonic()-t,1)}),flush=True)
    records={"train":{},"val":{}}
    errors=collections.Counter()
    samples={}
    for row in rows:
        id_=row["example_id"]
        try:
            url_list=row["provenance"]["pdb_urls"]
            if any(u not in paths for u in url_list):raise ValueError("PDB download missing")
            source=[read_pdb(paths[u]) for u in url_list]
            aligned=dict(match(row,source))
            records[row["split"]][id_]={
                "target_coords":aligned["target"],"binder_coords":aligned["binder"],
                "source_urls":url_list}
        except Exception as e:
            errors[str(e).split(" ")[0]]+=1
            if len(samples)<20:samples[id_]=str(e)
    results={
        "source_manifest_sha256":manifest["sha256"],
        "source_index":"PINDER 2024-02 TRAIN-derived manuscript source cohort",
        "atoms":["N","CA","C","O"],
        "no_imputed_oxygen":True,
        "alignment_max_allowed_abs_error_angstrom":0.015,
        "n_source_train":sum(r["split"]=="train" for r in rows),
        "n_source_val":sum(r["split"]=="val" for r in rows),
        "n_train_aligned":len(records["train"]),
        "n_val_aligned":len(records["val"]),
        "url_downloaded":len(paths),
        "url_errors":len(failures),
        "record_fail_reasons":dict(errors),
        "sample_failures":samples,
        "elapsed_sec":time.monotonic()-t,
        "split":records,
    }
    args.out.parent.mkdir(parents=True,exist_ok=True)
    torch.save(results,args.out)
    print(json.dumps({k:v for k,v in results.items() if k not in ("split","sample_failures")},indent=2),flush=True)
    print("SAMPLES",json.dumps(samples,indent=2),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--manifest",type=Path,required=True)
    p.add_argument("--cache-dir",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--workers",type=int,default=12)
    run(p.parse_args())
