"""Cache structure-only embeddings using official pretrained CA-ProteinMPNN.

Borrow architecture insight from LM-Design: a pretrained structural encoder
produces features that a separate ESM adapter can cross-attend to.
Official LM-Design instead used ProteinMPNN-CMLM and 650M ESM. This is
an explicitly scaled-down *adaptation*, not an official LM-Design reproduction.
Original final holdout is never read.
"""
import argparse,sys,json,torch,hashlib,time
from pathlib import Path
from interface_esm.data.dataset import read_manifest, record_to_pair

OFFICIAL=Path("/mnt/d/RA_SACT_ExternalBenchmark_20261021/external_official/ProteinMPNN")
sys.path.insert(0,str(OFFICIAL))
from protein_mpnn_utils import ProteinMPNN,gather_nodes

def load_encoder(weights):
    d=torch.load(weights,map_location="cpu",weights_only=False)
    model=ProteinMPNN(num_letters=21,node_features=128,edge_features=128,
         hidden_dim=128,num_encoder_layers=3,num_decoder_layers=3,
         k_neighbors=int(d["num_edges"]),augment_eps=0.,dropout=0.,ca_only=True)
    model.load_state_dict(d["model_state_dict"],strict=True)
    return model.requires_grad_(False).eval()

def structural_features(model,pair):
    tgt,bnd=pair.target,pair.binder
    for chain in (tgt,bnd):
        if not bool(chain.atom_mask.all()):
            raise ValueError("Unresolved backbone coordinates disallowed")
    nt=len(tgt.sequence);nb=len(bnd.sequence)
    ca=torch.cat((tgt.backbone[:,1],bnd.backbone[:,1]),dim=0)[None]
    mask=torch.ones(1,nt+nb)
    residue_idx=torch.cat((torch.arange(nt),torch.arange(nb)+nt+100))[None]
    chain_label=torch.cat((torch.ones(nt),torch.full((nb,),2.)))[None]
    with torch.inference_mode():
        e,j=model.features(ca,mask,residue_idx,chain_label)
        h=model.W_e(e)
        v=torch.zeros((1,nt+nb,h.shape[-1]))
        m=mask.unsqueeze(-1)*gather_nodes(mask.unsqueeze(-1),j).squeeze(-1)
        for layer in model.encoder_layers:
            v,h=layer(v,h,j,mask,m)
    return v[0,nt:].detach().clone(),v[0,:nt].detach().clone()

def run(args):
    torch.set_num_threads(2)
    if args.out.exists():raise ValueError("Refusing overwrite existing structural cache")
    doc=read_manifest(args.manifest)
    esmcache=torch.load(args.esm_cache,map_location="cpu",weights_only=False)
    if doc["sha256"]!=esmcache["manifest_sha256"]:
        raise ValueError("Manifest must equal frozen ESM baseline split")
    weights_sha=hashlib.sha256(args.weights.read_bytes()).hexdigest()
    model=load_encoder(args.weights)
    output={"manifest_sha256":doc["sha256"],"weights_sha256":weights_sha,
            "encoder":"official ProteinMPNN CA-only, v_48_020 pretrained weights, 48-neighbor",
            "architecture_status":"LM-Design-inspired adapter reference, not official 650M",
            "split":{"train":{},"val":{}}}
    pairmap={r["example_id"]:record_to_pair(r) for r in doc["payload"]["records"]
             if r["split"] in {"train","val"}}
    t0=time.monotonic()
    for split in ("train","val"):
        for i,example in enumerate(esmcache[split]):
            pair=pairmap[example["example_id"]]
            binder,target=structural_features(model,pair)
            if binder.shape[0]!=example["n_binder"] or target.shape[0]!=example["n_target"]:
                raise AssertionError("Structure/sequence alignment mismatch")
            output["split"][split][example["example_id"]]={
                "binder_structure":binder,"target_structure":target}
            if (i+1)%50==0:
                print(json.dumps({"split":split,"count":i+1,
                                  "total":len(esmcache[split]),
                                  "elapsed_s":round(time.monotonic()-t0,2)}),flush=True)
    args.out.parent.mkdir(parents=True,exist_ok=True)
    torch.save(output,args.out)
    print(json.dumps({"complete":True,"train":len(output["split"]["train"]),
        "val":len(output["split"]["val"]),"seconds":round(time.monotonic()-t0,2),
        "checkpoint_sha256":weights_sha,"path":str(args.out)}),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--manifest",type=Path,required=True)
    p.add_argument("--esm-cache",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--weights",type=Path,default=OFFICIAL/"ca_model_weights/v_48_020.pt")
    run(p.parse_args())
