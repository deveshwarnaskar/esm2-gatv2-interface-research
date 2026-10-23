"""V62 topology ablation: wider 12A oriented interchain contact graph.

Experimental ONLY. Both graph model variants use the identical graph and
source-derived train/development examples; pretrained CMLM labels unchanged.
8A and 12A are hypotheses, neither automatically chemically valid as bonds.
"""
import argparse,torch,json,collections,hashlib,time
from pathlib import Path
from interface_esm.oriented_graph import build_oriented_interface_graph


def run(args):
    t=time.monotonic()
    torch.set_num_threads(2)
    if args.out.exists():raise FileExistsError("Do not overwrite topology source cache")
    base=torch.load(args.esm_cache,map_location="cpu",weights_only=False)
    four=torch.load(args.fouratom,map_location="cpu",weights_only=False)
    if base["manifest_sha256"]!=four["source_manifest_sha256"]:
        raise ValueError("Manifest mismatch")
    output={k:v for k,v in base.items() if k not in ("train","val")}
    output["train"]=[];output["val"]=[]
    distribution={}
    for split in ("train","val"):
        counts=[]
        for row in base[split]:
            id_=row["example_id"]
            four_atom=four["split"][split][id_]
            tgt=four_atom["target_coords"][:,:3,:]
            binder=four_atom["binder_coords"][:,:3,:]
            if len(tgt)!=row["n_target"] or len(binder)!=row["n_binder"]:
                raise ValueError("Alignment mismatch")
            graph=build_oriented_interface_graph(tgt,binder,cutoff=args.cutoff,n_rbf=16)
            updated=dict(row)
            updated["edge_index"]=graph.edge_index
            updated["edge_features"]=graph.edge_features
            output[split].append(updated)
            counts+=torch.bincount(graph.edge_index[1],minlength=graph.n_binder).tolist()
        distribution[split]={
            "n_binder_positions":len(counts),
            "zero_neighbor":sum(x==0 for x in counts),
            "one_neighbor":sum(x==1 for x in counts),
            "two_plus_neighbors":sum(x>=2 for x in counts),
            "max_degree":max(counts),
            "n_edges":sum(counts)
        }
    output["v62_graph_cutoff_A"]=args.cutoff
    output["v62_graph_source_sha256"]=hashlib.sha256(args.fouratom.read_bytes()).hexdigest()
    args.out.parent.mkdir(parents=True,exist_ok=True)
    torch.save(output,args.out)
    manifest={
        "n_train":len(output["train"]),"n_dev":len(output["val"]),
        "geometry_source_exact_aligned_PINDER_NCACO":True,
        "graph_cutoff_angstrom":args.cutoff,
        "cohort_sha256":base["manifest_sha256"],
        "distribution":distribution,"seconds":time.monotonic()-t,
        "graph_output_local_only":str(args.out)
    }
    args.manifest.write_text(json.dumps(manifest,indent=2)+"\n")
    print(json.dumps(manifest,indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--esm-cache",type=Path,required=True)
    p.add_argument("--fouratom",type=Path,required=True)
    p.add_argument("--cutoff",type=float,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--manifest",type=Path,required=True)
    run(p.parse_args())
