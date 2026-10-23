"""V58 CLI: score an ESM-2+interlayer-GATv2 native-contact complex.

Input: predicted/experimental bound-complex PDB, target/binder chain IDs.
No V49 measured inputs. Predicts masked interface residues, NOT affinity.
"""
from __future__ import annotations
import argparse, json, hashlib
from pathlib import Path
import torch
from Bio.PDB import PDBParser, MMCIFParser
from Bio.SeqUtils import seq1
from interface_esm.model import load_small_esm2
from interface_esm.oriented_graph import build_oriented_interface_graph
from interface_esm.v58_interlayer import InterlayerRegisteredGraph, RegisteredInterlayerESM

AA_ORDER="ACDEFGHIKLMNPQRSTVWY"


def read_chain(chain):
    seq, bb, residue_ids=[],[],[]
    for r in chain.get_residues():
        if r.id[0] != " ":
            continue
        name=seq1(r.resname, custom_map={"UNK":"X"}).upper()
        if name not in AA_ORDER:
            raise ValueError(f"Noncanonical/unknown residue {r.resname} {r.id}")
        atoms=[]
        for label in ("N","CA","C"):
            if label not in r:
                raise ValueError(f"Missing {label} atom at {r.id} in chain {chain.id}")
            atom=r[label]
            if atom.is_disordered() and atom.get_altloc() not in (" ","A"):
                raise ValueError(f"Unresolved alternate conformation for {label} at {r.id}")
            atoms.append(atom.get_coord().tolist())
        seq.append(name); bb.append(atoms);residue_ids.append(str(r.id))
    if not seq:
        raise ValueError(f"Chain {chain.id} has no supported amino-acid residues")
    return "".join(seq), torch.tensor(bb,dtype=torch.float32), residue_ids


def run(args):
    if args.target_chain == args.binder_chain:
        raise ValueError("Target and binder must be distinct chains")
    suffix=args.complex_file.suffix.lower()
    if suffix in (".cif",".mmcif"):
        structure=MMCIFParser(QUIET=True).get_structure("complex",str(args.complex_file))
    elif suffix==".pdb":
        structure=PDBParser(QUIET=True).get_structure("complex",str(args.complex_file))
    else:
        raise ValueError("Use PDB or mmCIF input")
    model=next(structure.get_models())
    for c in (args.target_chain,args.binder_chain):
        if c not in model:
            raise ValueError(f"Chain {c!r} missing from complex structure")
    seq_t,bb_t,ids_t=read_chain(model[args.target_chain])
    seq_b,bb_b,ids_b=read_chain(model[args.binder_chain])
    if len(seq_t)+2>1024 or len(seq_b)+2>1024:
        raise ValueError("ESM-2 t6 sequence length limit exceeded")
    graph=build_oriented_interface_graph(bb_t,bb_b)
    selected=graph.edge_index[1].unique(sorted=True).tolist()
    if not selected:
        raise ValueError("No interface contacts within the fixed 8-Angstrom CA cutoff")
    if args.positions:
        chosen=[int(s)-1 for s in args.positions.split(",")]
        if len(chosen)!=len(set(chosen)) or set(chosen)-set(selected):
            raise ValueError("Only unique 1-based interface binder positions are supported")
    else:
        chosen=selected[:args.max_positions]
    if not chosen:
        raise ValueError("No chosen positions")
    torch.set_num_threads(2)
    backbone,alpha=load_small_esm2()
    backbone.eval()
    adapter=InterlayerRegisteredGraph(backbone.embed_dim)
    checkpoint=torch.load(args.checkpoint,map_location="cpu",weights_only=False)
    meta=checkpoint["metadata"]
    if meta["arch"]!="v58_registered_interlayer" or meta["esm"]!="esm2_t6_8M_UR50D" or meta["after_layer"]!=3:
        raise ValueError("Incompatible V58 interlayer checkpoint metadata")
    adapter=InterlayerRegisteredGraph(backbone.embed_dim,attention=meta["attention"],
                                      max_relative_change=meta["cap"],probe_cf=meta["probe_cf"])
    adapter.load_state_dict(checkpoint["adapter"],strict=True)
    net=RegisteredInterlayerESM(backbone,adapter,after_layer=3).eval()
    converter=alpha.get_batch_converter()
    _,_,bt=converter([("binder",seq_b)])
    _,_,tt=converter([("target",seq_t)])
    masked=bt.clone()
    masked[0,torch.tensor(chosen,dtype=torch.long)+1]=alpha.mask_idx
    with torch.no_grad():
        th=backbone(tt,repr_layers=[3])["representations"][3][0,1:-1]
        native_logits=backbone(masked)["logits"]
        fused_logits=net(masked,th,graph)
        reference=native_logits.softmax(-1)
        probs=fused_logits.softmax(-1)
    token_ids=[alpha.get_idx(a) for a in AA_ORDER]
    outputs=[]
    for idx in chosen:
        vals=sorted(((aa,float(probs[0,idx+1,t])) for aa,t in zip(AA_ORDER,token_ids)),
                    key=lambda p:p[1],reverse=True)
        wt=seq_b[idx]
        outputs.append({
          "binder_position_1based":idx+1, "pdb_residue_id":ids_b[idx],
          "input_aa":wt, "esm2_input_aa_probability":float(reference[0,idx+1,alpha.get_idx(wt)]),
          "interlayer_input_aa_probability":float(probs[0,idx+1,alpha.get_idx(wt)]),
          "esm2_top1": AA_ORDER[max(range(20),key=lambda k:reference[0,idx+1,token_ids[k]].item())],
          "gatv2_top1":vals[0][0],
          "gatv2_top5":[{"aa":aa,"prob":prob} for aa,prob in vals[:5]]
        })
    design=None
    if args.greedy_iterations:
        if not 1<=args.greedy_iterations<=len(chosen):
            raise ValueError("greedy_iterations must be in [1, selected interface positions]")
        # Unvalidated fixed-backbone refinement heuristic. At every iteration,
        # update the candidate context, mask exactly one residue, and recompute
        # the remaining ESM layers after the same registered GATv2 intervention.
        working=bt.clone()
        design_mutations=[]
        with torch.no_grad():
            for idx in chosen[:args.greedy_iterations]:
                before=working[0,idx+1].item()
                single=working.clone()
                single[0,idx+1]=alpha.mask_idx
                step_logits=net(single,th,graph)[0,idx+1,token_ids]
                predicted=int(step_logits.argmax().item())
                after=token_ids[predicted]
                working[0,idx+1]=after
                design_mutations.append({
                    "position_1based":idx+1, "from":alpha.get_tok(before),
                    "to":AA_ORDER[predicted],
                    "pdb_residue_id":ids_b[idx]
                })
        designed="".join(alpha.get_tok(tok.item()) for tok in working[0,1:-1])
        design={
           "status":"FIXED_BACKBONE_SEQUENCE_HEURISTIC_NOT_VALIDATED_AFFINITY",
           "original_binder_sequence":seq_b,
           "proposed_binder_sequence":designed,
           "updates":design_mutations,
           "binding_improvement_demonstrated":False,
        }
    digest=hashlib.sha256(args.complex_file.read_bytes()).hexdigest()
    report={
        "status":"INTERLAYER_ESM2_GATV2_INFERENCE_WORKS_NOT_VALIDATED_BINDER_DESIGN",
        "model":"V58 frozen official ESM2 8M + trained internal GATv2",
        "graph_location":"between transformer layers 3 and 4",
        "input_complex_sha256":digest,"target_chain":args.target_chain,
        "binder_chain":args.binder_chain, "n_target":len(seq_t),
        "n_binder":len(seq_b), "n_contacts":int(graph.edge_index.shape[1]),
        "checkpoint_seed":meta["seed"], "input_requires_experiment":False,
        "binding_affinity_predicted":False,
        "measured_mutation_panels_used":False,
        "masking":"all selected residues masked simultaneously before any binder ESM-2 forward",
        "predictions":outputs, "optional_fixed_backbone_refinement":design
    }
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(json.dumps({"status":"success","positions":len(chosen),
                      "target_length":len(seq_t),"binder_length":len(seq_b),
                      "interface_edges":int(graph.edge_index.shape[1]),"output":str(args.out)}),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--complex-file",type=Path,required=True)
    p.add_argument("--target-chain",required=True)
    p.add_argument("--binder-chain",required=True)
    p.add_argument("--checkpoint",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--positions",help="1-based comma separated binder positions")
    p.add_argument("--max-positions",type=int,default=5)
    p.add_argument("--greedy-iterations",type=int,default=0,help="Experimental sequential sequence update count")
    run(p.parse_args())


