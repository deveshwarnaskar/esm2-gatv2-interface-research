"""LM-Design-style fixed-backbone sequence refinement with optional GATv2.

Reference reproduction is SCALED DOWN, not the original LM-Design 650M.
Takes bound target/binder PDB/mmCIF with assigned sequences.
Uses official pretrained CA ProteinMPNN encoder and official ESM-2 8M,
with optional trained target-binder GATv2 branch.

Five denoising-like refinement passes approximate an LM-Design decoding motif;
they are NOT identical to the official ProteinMPNN-CMLM initialization.
This does NOT predict binding affinity or validate de novo sequences.
"""
from __future__ import annotations
import argparse,json,sys,hashlib
from pathlib import Path
from types import SimpleNamespace
import torch
from Bio.PDB import PDBParser,MMCIFParser
from v58_predict_interface import read_chain, AA_ORDER
from v59_cache_pretrained_structure import load_encoder,structural_features,OFFICIAL
from interface_esm.model import load_small_esm2
from interface_esm.oriented_graph import build_oriented_interface_graph
from interface_esm.v59_lmdesign_adapter import LMDesignScaledAdapter,LMDesignScaledESM


def run(args):
    if args.target_chain==args.binder_chain:raise ValueError("Distinct target and binder required")
    suffix=args.pdb.suffix.lower()
    if suffix==".pdb": structure=PDBParser(QUIET=True).get_structure("pair",str(args.pdb))
    elif suffix in (".cif",".mmcif"):structure=MMCIFParser(QUIET=True).get_structure("pair",str(args.pdb))
    else:raise ValueError("Expected .pdb/.cif/.mmcif structure")
    mdl=next(structure.get_models())
    seq_t,bb_t,_=read_chain(mdl[args.target_chain])
    seq_b,bb_b,ids_b=read_chain(mdl[args.binder_chain])
    if max(len(seq_t),len(seq_b))>1020:
        raise ValueError("ESM2 context window exceeded")
    graph=build_oriented_interface_graph(bb_t,bb_b)
    available=sorted(set(graph.edge_index[1].tolist()))
    if not available:raise ValueError("No target-binder C-alpha contacts")
    if args.positions:
        chosen=[int(x)-1 for x in args.positions.split(",")]
        if len(chosen)!=len(set(chosen)) or (set(chosen)-set(available)):
            raise ValueError("Choose unique 1-based interface positions")
    else:
        chosen=available[:args.max_positions]
    if not chosen:raise ValueError("No positions selected")
    if not 1<=args.iterations<=20:raise ValueError("iterations must be 1-20")
    torch.set_num_threads(2)
    backbone,alphabet=load_small_esm2()
    checkpoint=torch.load(args.checkpoint,map_location="cpu",weights_only=False)
    meta=checkpoint["metadata"]
    if meta["esm"]!="esm2_t6_8M_UR50D" or meta["arm"] not in ("lm_only","lm_gatv2"):
        raise ValueError("Wrong model family in checkpoint")
    weights=OFFICIAL/"ca_model_weights/v_48_020.pt"
    if hashlib.sha256(weights.read_bytes()).hexdigest()!=meta["structure_weights_sha256"]:
        raise ValueError("Pretrained official CA-ProteinMPNN checkpoint SHA mismatch")
    mpnn=load_encoder(weights)
    pair=SimpleNamespace(
      target=SimpleNamespace(sequence=seq_t,backbone=bb_t,atom_mask=torch.ones(len(seq_t),3,dtype=torch.bool)),
      binder=SimpleNamespace(sequence=seq_b,backbone=bb_b,atom_mask=torch.ones(len(seq_b),3,dtype=torch.bool)))
    binder_struct,target_struct=structural_features(mpnn,pair)
    adapter=LMDesignScaledAdapter(backbone.embed_dim,
       use_graph=meta["arm"]=="lm_gatv2",max_relative_change=meta["cap"])
    adapter.load_state_dict(checkpoint["adapter"],strict=True)
    net=LMDesignScaledESM(backbone,adapter).eval()
    converter=alphabet.get_batch_converter()
    _,_,bt=converter([("binder",seq_b)])
    _,_,tt=converter([("target",seq_t)])
    with torch.inference_mode():
        target_states=backbone(tt,repr_layers=[3])["representations"][3][0,1:-1]
    tokens=[alphabet.get_idx(aa) for aa in AA_ORDER]
    chosen_t=torch.tensor(chosen,dtype=torch.long)+1
    output_tokens=bt.clone()
    output_tokens[0,chosen_t]=alphabet.mask_idx
    trace=[]
    with torch.no_grad():
        for step in range(args.iterations):
            logits=net(output_tokens,target_states,binder_struct,graph)
            aa_logits=logits[0,chosen_t][:,tokens]
            pick=aa_logits.argmax(-1)
            new=torch.tensor([tokens[int(i)] for i in pick])
            output_tokens[0,chosen_t]=new
            sequence="".join(alphabet.get_tok(int(t)) for t in output_tokens[0,1:-1])
            trace.append({"iteration":step+1,"proposed_sequence":sequence,
               "changed_positions_from_input":sum(sequence[i]!=seq_b[i] for i in chosen)})
    final=trace[-1]["proposed_sequence"]
    args.out.parent.mkdir(parents=True,exist_ok=True)
    result={
      "status":"TRAINED_LMDESIGN_SCALED_SEQUENCE_REFINEMENT_NOT_AFFINITY_VALIDATION",
      "official_paper_model":False,"model":"ESM2 8M + pretrained CA-ProteinMPNN structure adapter",
      "optional_gatv2":meta["arm"]=="lm_gatv2",
      "input_complex_sha256":hashlib.sha256(args.pdb.read_bytes()).hexdigest(),
      "target_chain":args.target_chain,"binder_chain":args.binder_chain,
      "n_target":len(seq_t),"n_binder":len(seq_b),"interface_edges":int(graph.edge_index.shape[1]),
      "input_binder_sequence":seq_b,"final_candidate_sequence":final,
      "selected_positions_1based":[x+1 for x in chosen],
      "changes":[{"position_1based":i+1,"from":seq_b[i],"to":final[i],
                 "pdb_residue_id":ids_b[i]} for i in chosen if seq_b[i]!=final[i]],
      "iterative_refinement_trace":trace,"iterations":args.iterations,
      "binding_affinity_predicted":False,"experimental_binding_verified":False,
      "important_limit":"native binder sequence fixed outside design positions; true de novo conditioning requires upstream binder sequence",
    }
    args.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(json.dumps({"success":True,"iterations":len(trace),
                      "sequence_length":len(seq_b),"changed":len(result["changes"]),
                      "out":str(args.out)}),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--pdb",type=Path,required=True)
    p.add_argument("--target-chain",required=True)
    p.add_argument("--binder-chain",required=True)
    p.add_argument("--checkpoint",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--max-positions",type=int,default=5)
    p.add_argument("--positions")
    p.add_argument("--iterations",type=int,default=5)
    run(p.parse_args())
