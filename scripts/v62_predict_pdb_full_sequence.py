"""Predict FULL binder amino-acid sequence with pretrained CMLM + ESM2 8M.

Uses actual published pretrained ByProt ProteinMPNN-CMLM encoder+decoder,
then the trained V61 ESM2 8M structure-conditioned adapter optionally with
target-interface GATv2, and five-pass skeptical full-sequence refinement.

Input PDB has target and binder BACKBONE in one coordinate frame. Binder
sequence identities in PDB are NOT fed to the model (except for reporting
a comparison when requested); target sequence remains visible, as in protein
binder design. No experimental mutation panel is required.

Does not predict or establish successful binding or affinity.
"""
from __future__ import annotations
import argparse,hashlib,json,sys
from pathlib import Path
import torch
from Bio.PDB import PDBParser, MMCIFParser
from Bio.SeqUtils import seq1
from interface_esm.model import load_small_esm2
from interface_esm.oriented_graph import build_oriented_interface_graph
from interface_esm.v61_cmlm_fusion import CMLMReferenceFusion,refine_sequence

sys.path.insert(0,"/mnt/d/V60_Official_LMDesign_Baseline_20261023/scripts")
from v60_official_encoder_probe import load_official_encoder,CHECKPOINT
from v61_pretrained_cmlm_initializer import pretrained_models,cmlm_init


def chain_atoms(chain):
    four=[];three=[];seq=[]
    for r in chain:
        if r.id[0]!=" ":continue
        aa=seq1(r.resname,custom_map={"UNK":"X"}).upper()
        if aa not in "ACDEFGHIKLMNPQRSTVWY":continue
        missing=[a for a in ("N","CA","C","O") if a not in r]
        if missing:raise ValueError(f"Missing original {missing} at {chain.id}/{r.id}")
        four.append([r[a].get_coord().tolist() for a in ("N","CA","C","O")])
        three.append([r[a].get_coord().tolist() for a in ("N","CA","C")])
        seq.append(aa)
    if not seq:raise ValueError("No usable protein residues in chain "+chain.id)
    return "".join(seq),torch.tensor(four,dtype=torch.float32),torch.tensor(three,dtype=torch.float32)


def run(args):
    if args.target_chain==args.binder_chain:
        raise ValueError("Target and binder chains must be distinct")
    if not 1<=args.iterations<=20:
        raise ValueError("iterations must be in 1..20")
    torch.set_num_threads(2)
    path=args.pdb
    if path.suffix.lower()==".pdb":
        pdb=PDBParser(QUIET=True).get_structure("complex",str(path))
    elif path.suffix.lower() in (".cif",".mmcif"):
        pdb=MMCIFParser(QUIET=True).get_structure("complex",str(path))
    else:
        raise ValueError("Input complex must be .pdb or .cif")
    model=next(pdb.get_models())
    for c in (args.target_chain,args.binder_chain):
        if c not in model:raise ValueError(f"Chain {c} absent")
    target,coords_t,bb_t=chain_atoms(model[args.target_chain])
    binder_native,coords_b,bb_b=chain_atoms(model[args.binder_chain])
    if len(binder_native)+2>1024 or len(target)+2>1024:
        raise ValueError("ESM2 t6 sequence length exceeds allowed tokens")
    encoder,decoder=pretrained_models()
    initial_seq,init_stats,initial_logits=cmlm_init(encoder,decoder,coords_t,coords_b,target)
    if len(initial_seq)!=len(binder_native):
        raise AssertionError("CMLM full binder proposal not aligned with backbone")
    n_t,n_b=len(target),len(initial_seq)
    x=torch.cat((coords_t,coords_b))[None]
    valid=torch.ones(1,n_t+n_b)
    residue_idx=torch.cat((torch.arange(n_t),torch.arange(n_b)+n_t+100))[None]
    chain_idx=torch.cat((torch.ones(n_t),torch.full((n_b,),2)))[None]
    with torch.no_grad():
        cmlm_out=encoder(x,valid,residue_idx=residue_idx,chain_idx=chain_idx)
    nodes=cmlm_out["node_feats"][0]
    features={"target_structure":nodes[:n_t].detach().clone(),
              "binder_structure":nodes[n_t:].detach().clone()}
    backbone,alphabet=load_small_esm2()
    backbone.eval()
    _,_,target_ids=alphabet.get_batch_converter()([("target",target)])
    with torch.no_grad():
        target_states=backbone(target_ids,repr_layers=[3])["representations"][3][0,1:-1]
    graph=build_oriented_interface_graph(bb_t,bb_b,cutoff=args.graph_cutoff)
    if graph.edge_index.shape[1]==0:
        raise ValueError("No target-binder CA contacts (graph branch has no signal)")
    data={
       "labels":torch.empty(n_b,dtype=torch.long),  # length ONLY; native binder AA not used
       "target_h":target_states,"edge_index":graph.edge_index,
       "edge_features":graph.edge_features,
       "n_target":n_t,"n_binder":n_b,
    }
    loaded=torch.load(args.checkpoint,map_location="cpu",weights_only=False)
    meta=loaded["metadata"]
    if meta["version"]!="v61_cmlm_anchored" or meta["esm"]!="esm2_t6_8M_UR50D":
        raise ValueError("Wrong version or official ESM2 model")
    if meta["original_cmlm_weights_sha256"]!=hashlib.sha256(CHECKPOINT.read_bytes()).hexdigest():
        raise ValueError("Original CMLM checkpoint SHA mismatch")
    fusion=CMLMReferenceFusion(backbone,mode=meta["arm"]).attach_alphabet(alphabet)
    missing,unexpected=fusion.load_state_dict(loaded["adapter_and_router"],strict=False)
    expected=set(k for k in fusion.state_dict() if k.startswith("language.backbone."))
    if set(missing)!=expected or unexpected:
        raise ValueError(f"Adapter state mismatch: missing={missing[:5]} unexpected={unexpected[:5]}")
    if abs(float(meta.get("graph_cutoff_A",8.0))-args.graph_cutoff)>1e-6:
        raise ValueError("Graph cutoff mismatch with trained checkpoint")
    fusion.language.after_layer=int(meta.get("after_layer",6))
    fusion.eval()
    result=refine_sequence(fusion,alphabet,data,features,
              {"sequence":initial_seq,"logits_20":initial_logits},
              iterations=args.iterations)
    prediction=result["sequence"]
    report={
        "status":"V62_GATED_MIDLAYER_OR_LAST_LAYER_PDB_INFERENCE_COMPLETED",
        "input_PDB_sha256":hashlib.sha256(path.read_bytes()).hexdigest(),
        "target_chain":args.target_chain,"binder_chain":args.binder_chain,
        "target_residues":n_t,"binder_residues":n_b,
        "interface_contacts":int(graph.edge_index.shape[1]),
        "arm":meta["arm"],"seed":meta["seed"],
        "injection_after_transformer_layer":fusion.language.after_layer,
        "contact_graph_cutoff_A":args.graph_cutoff,
        "structure_encoder_decoder":"Original pretrained ByProt ProteinMPNN-CMLM",
        "language_model":"frozen official ESM2_t6_8M",
        "original_binder_native_residues_used_as_model_input":False,
        "pretrained_cmlm_initial_sequence":initial_seq,
        "proposed_complete_binder_sequence":prediction,
        "positions_changed_from_CMLM":sum(a!=b for a,b in zip(prediction,initial_seq)),
        "five_step_refinement":result["iterations"],
        "experimental_validation":False,
        "affinity_predicted":False,
    }
    if args.compare_native:
        report["native_sequence_comparison_diagnostic_only"]={
            "native_sequence_in_pdb":binder_native,
            "initial_CMLM_recovery":sum(a==b for a,b in zip(initial_seq,binder_native))/n_b,
            "refined_recovery":sum(a==b for a,b in zip(prediction,binder_native))/n_b,
        }
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(json.dumps({"status":"SUCCESS","arm":meta["arm"],
                      "binder_residues":n_b,"target_residues":n_t,
                      "pretrained_CMLM_vs_refined_changes":report["positions_changed_from_CMLM"],
                      "output":str(args.out)}),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pdb",type=Path,required=True)
    p.add_argument("--target-chain",required=True)
    p.add_argument("--binder-chain",required=True)
    p.add_argument("--checkpoint",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--iterations",type=int,default=5)
    p.add_argument("--graph-cutoff",type=float,choices=(8.0,12.0),default=8.0)
    p.add_argument("--compare-native",action="store_true")
    run(p.parse_args())
