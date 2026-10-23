"""LM-Design-style ESM-2 + pretrained ProteinMPNN + structural GATv2 inference.

Run on a bound target/binder PDB/mmCIF complex, NOT on a standalone sequence.
Produces native-interface position amino-acid proposals and optional
multi-iteration fixed-backbone denoising. It does not predict affinity and
has NOT been validated experimentally as de novo binder design.
"""
from __future__ import annotations
import argparse, hashlib, json, sys
from pathlib import Path
from types import SimpleNamespace

import torch
from Bio.PDB import PDBParser, MMCIFParser
from interface_esm.model import load_small_esm2
from interface_esm.oriented_graph import build_oriented_interface_graph
from interface_esm.v59_lmdesign_adapter import LMDesignScaledAdapter, LMDesignScaledESM
from v59_cache_pretrained_structure import load_encoder, structural_features
from v58_predict_interface import read_chain, AA_ORDER


def run(args):
    if args.target_chain==args.binder_chain:
        raise ValueError("Target and binder must be different chains")
    if args.iterations<1 or args.iterations>8:
        raise ValueError("Allowed refinement iterations: 1 through 8")
    fmt=args.complex_file.suffix.lower()
    if fmt==".pdb":
        structure=PDBParser(QUIET=True).get_structure("design",str(args.complex_file))
    elif fmt in (".cif",".mmcif"):
        structure=MMCIFParser(QUIET=True).get_structure("design",str(args.complex_file))
    else:
        raise ValueError("Input must be PDB or mmCIF")
    model=next(structure.get_models())
    for chainid in (args.target_chain,args.binder_chain):
        if chainid not in model:
            raise ValueError(f"Missing chain {chainid!r}")
    seq_t,bb_t,ids_t=read_chain(model[args.target_chain])
    seq_b,bb_b,ids_b=read_chain(model[args.binder_chain])
    if len(seq_t)+2>1024 or len(seq_b)+2>1024:
        raise ValueError("ESM-2 token length limit")
    g=build_oriented_interface_graph(bb_t,bb_b)
    interface=g.edge_index[1].unique(sorted=True).tolist()
    if args.positions:
        chosen=[int(part)-1 for part in args.positions.split(",")]
        if len(set(chosen))!=len(chosen) or not set(chosen).issubset(set(interface)):
            raise ValueError("All distinct 1-based requested positions must contact target")
    else:
        if args.max_positions<=0:raise ValueError("Positive max_positions required")
        chosen=interface[:args.max_positions]
    if not chosen:raise ValueError("No CA target/binder interface contacts")
    torch.set_num_threads(2)
    checkpoint=torch.load(args.checkpoint,map_location="cpu",weights_only=False)
    meta=checkpoint["metadata"]
    if meta["arm"]!="lm_struct_gatv2" or meta["esm"]!="esm2_t6_8M_UR50D":
        raise ValueError("This CLI requires a trained V59 structural-key GATv2 checkpoint")
    h=hashlib.sha256(args.proteinmpnn_weights.read_bytes()).hexdigest()
    if meta["structure_weights_sha256"]!=h:
        raise ValueError("CA-ProteinMPNN weights checksum mismatch")
    pretrained=load_encoder(args.proteinmpnn_weights)
    target=SimpleNamespace(sequence=seq_t,backbone=bb_t,
                           atom_mask=torch.ones(len(seq_t),3,dtype=torch.bool))
    binder=SimpleNamespace(sequence=seq_b,backbone=bb_b,
                           atom_mask=torch.ones(len(seq_b),3,dtype=torch.bool))
    cb,ct=structural_features(pretrained,SimpleNamespace(target=target,binder=binder))
    backbone,alpha=load_small_esm2()
    backbone.eval()
    a=LMDesignScaledAdapter(backbone.embed_dim,use_graph=True,
                  graph_position="structure",max_relative_change=meta["cap"])
    a.load_state_dict(checkpoint["adapter"],strict=True)
    net=LMDesignScaledESM(backbone,a).eval()
    _,_,tok_t=alpha.get_batch_converter()([("target",seq_t)])
    _,_,tok_b=alpha.get_batch_converter()([("binder",seq_b)])
    aa_ids=torch.tensor([alpha.get_idx(c) for c in AA_ORDER],dtype=torch.long)
    ix=torch.tensor(chosen,dtype=torch.long)+1
    selected=torch.empty((len(chosen),len(AA_ORDER)))
    traces=[]
    with torch.no_grad():
        th=backbone(tok_t,repr_layers=[3])["representations"][3][0,1:-1]
        current=tok_b.clone()
        current[0,ix]=alpha.mask_idx
        original=current.clone()
        for step in range(args.iterations):
            logits=net(current,th,cb,g,ct)
            step_probs=logits[0,ix][:,aa_ids].softmax(-1)
            choices=step_probs.argmax(-1)
            next_tokens=aa_ids[choices]
            changed=int((current[0,ix]!=next_tokens).sum().item())
            current[0,ix]=next_tokens
            selected=step_probs.clone()
            traces.append({
                "iteration":step+1,
                "updated_positions":changed,
                "mean_top_candidate_probability":float(step_probs.max(-1).values.mean()),
            })
            # Original LM-Design uses iterative denoising; here context contains
            # preceding predictions on subsequent passes (same trained adapter).
            if changed==0:break
    proposal="".join(alpha.get_tok(int(token)) for token in current[0,1:-1])
    if len(proposal)!=len(seq_b):raise AssertionError("Sequence length corrupted")
    profiles=[]
    for idx,pos in enumerate(chosen):
        order=selected[idx].argsort(descending=True)
        top=[{"aa":AA_ORDER[int(j)],"prob":float(selected[idx,int(j)])}
             for j in order[:5]]
        profiles.append({"binder_position_1based":pos+1,
                         "pdb_residue_id":ids_b[pos],
                         "original_aa":seq_b[pos],
                         "proposed_aa":proposal[pos],
                         "top5_final_iteration":top})
    report={
      "status":"FULL_LM_STYLE_STRUCTURAL_GATV2_INFERENCE_SMOKE_NOT_BINDING_VALIDATION",
      "architecture":"official ESM2 8M + official pretrained CA-ProteinMPNN + in-transformer cross-attention FFN and structural-key GATv2",
      "comparison_to_published_LMDesign":"small-model-inspired adaptation, not original ESM2 650M/CMLM implementation",
      "target_chain":args.target_chain,"binder_chain":args.binder_chain,
      "target_length":len(seq_t),"binder_length":len(seq_b),
      "interface_edges":int(g.edge_index.size(1)),
      "target_binder_PDB_SHA256":hashlib.sha256(args.complex_file.read_bytes()).hexdigest(),
      "checkpoint_seed":meta["seed"],"proteinmpnn_weights_sha256":h,
      "measured_response_data_required":False,
      "binding_affinity_predicted":False,
      "binding_specificity_predicted":False,
      "original_binder_sequence":seq_b,
      "proposed_binder_sequence":proposal,
      "n_mutated_residues":sum(x!=y for x,y in zip(seq_b,proposal)),
      "refinement_trace":traces,
      "residue_predictions":profiles,
      "claim_warning":"fixed-backbone sequence heuristic; no independent binding/stability/de novo validation"
    }
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(json.dumps({"status":"worked","target_residues":len(seq_t),
                      "binder_residues":len(seq_b),
                      "interface_positions_scored":len(chosen),
                      "iterations":len(traces),
                      "proposed_changes":report["n_mutated_residues"],
                      "output":str(args.out)}),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--complex-file",type=Path,required=True)
    parser.add_argument("--target-chain",required=True)
    parser.add_argument("--binder-chain",required=True)
    parser.add_argument("--checkpoint",type=Path,required=True)
    parser.add_argument("--proteinmpnn-weights",type=Path,
       default=Path("/mnt/d/RA_SACT_ExternalBenchmark_20261021/external_official/ProteinMPNN/ca_model_weights/v_48_020.pt"))
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--positions",help="Comma-separated 1-based binder contact positions")
    parser.add_argument("--max-positions",type=int,default=5)
    parser.add_argument("--iterations",type=int,default=5)
    run(parser.parse_args())
