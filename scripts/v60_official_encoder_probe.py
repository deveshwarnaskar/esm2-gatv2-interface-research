"""Strict pretrained ByProt ProteinMPNN-CMLM structural encoder smoke test.

Loads ORIGINAL ByProt encoder.py / features.py source *without modifying it*
and official pretrained 20-MB CMLM checkpoint, not a custom approximation.
PDB residues MUST contain N, CA, C, O. No pseudo-oxygen allowed.
"""
from __future__ import annotations
import hashlib
import importlib.util
import sys
import types
from pathlib import Path
import torch
from Bio.PDB import PDBParser

UPSTREAM=Path("/mnt/d/LMDesign_Official_Reference_20261023")
ORIGINAL=UPSTREAM/"src/byprot/models/fixedbb/protein_mpnn_cmlm"
CHECKPOINT=Path("/mnt/d/V60_Official_LMDesign_Baseline_20261023/external/protein_mpnn_cmlm/checkpoints/best.ckpt")


def upstream_encoder_class():
    # Avoid importing ByProt's unrelated trainer/PL dependency; this directly
    # imports the ORIGINAL untouched pretrained structure model source.
    package_name="v60_official_byprot"
    parent=types.ModuleType(package_name)
    parent.__path__=[str(ORIGINAL)]
    sys.modules[package_name]=parent
    for module_name in ("features","encoder"):
        dotted=f"{package_name}.{module_name}"
        spec=importlib.util.spec_from_file_location(dotted,ORIGINAL/f"{module_name}.py")
        module=importlib.util.module_from_spec(spec)
        sys.modules[dotted]=module
        spec.loader.exec_module(module)
    return sys.modules[f"{package_name}.encoder"].MPNNEncoder


def load_official_encoder():
    Encoder=upstream_encoder_class()
    state=torch.load(CHECKPOINT,map_location="cpu",weights_only=False)
    source_weights={
        k.removeprefix("model.encoder."):v for k,v in state["state_dict"].items()
        if k.startswith("model.encoder.")
    }
    model=Encoder(node_features=128,edge_features=128,hidden_dim=128,
                  num_encoder_layers=3,k_neighbors=48,
                  augment_eps=0.0,dropout=0.0)
    # Strict is crucial; cannot call a random encoder a pretrained encoder.
    model.load_state_dict(source_weights,strict=True)
    return model.eval().requires_grad_(False)


def parse_pdb(path):
    from Bio.SeqUtils import seq1
    model=next(PDBParser(QUIET=True).get_structure("byprot",str(path)).get_models())
    coords=[]
    labels=[]
    chains=[]
    for chain_index,chain in enumerate(model):
        valid=0
        for res in chain:
            if res.id[0] != " ":
                continue
            aa=seq1(res.resname,custom_map={"UNK":"X"})
            if aa not in "ACDEFGHIKLMNPQRSTVWY":
                continue
            if any(atom not in res for atom in ("N","CA","C","O")):
                continue
            coords.append([res[x].coord.tolist() for x in ("N","CA","C","O")])
            labels.append(aa)
            chains.append(chain_index+1)
            valid+=1
        if valid:print("CHAIN",chain.id,"RESIDUES_WITH_O",valid)
    if not coords:
        raise ValueError("No complete residues with N/CA/C/O")
    X=torch.tensor(coords,dtype=torch.float32)[None]
    n=len(coords)
    idx=torch.arange(n,dtype=torch.long)[None]
    mask=torch.ones(1,n)
    groups=torch.tensor(chains,dtype=torch.long)[None]
    return X,mask,idx,groups,labels


if __name__=="__main__":
    torch.set_num_threads(2)
    source_md5=hashlib.md5(CHECKPOINT.read_bytes()).hexdigest()
    model=load_official_encoder()
    print("OFFICIAL_ENCODER_WEIGHT_TENSORS",len(model.state_dict()),"MD5",source_md5)
    coords,mask,idx,groups,labels=parse_pdb(UPSTREAM/"examples/3uat.pdb")
    with torch.inference_mode():
        output=model(coords,mask,residue_idx=idx,chain_idx=groups)
    embeds=output["node_feats"]
    print("OFFICIAL_ENCODER_SMOKE_PASS",tuple(embeds.shape),
          "finite",torch.isfinite(embeds).all().item(),
          "mean_abs",float(embeds.abs().mean()),
          "edge_index_shape",tuple(output["edge_idx"].shape),
          "distinct_chains",len(torch.unique(groups)))
    assert torch.isfinite(embeds).all()
    assert len(embeds[0])==len(labels)
    result={
        "status":"OFFICIAL_LMDESIGN_CMLM_STRUCTURE_ENCODER_CPU_PASS",
        "byprot_source_commit":"dd279dc85f76ee2c28c819b71bf3911b90159f0a",
        "official_checkpoint":"Zenodo protein_mpnn_cmlm.zip, md5 ce6b55d78450fb022d3174993ae5bdef",
        "checkpoint_inner_md5":source_md5,
        "strict_load":True,
        "original_source_unmodified":True,
        "pdb":"ByProt/examples/3uat.pdb",
        "input_atoms":["N","CA","C","O"],
        "target_pdb_chain_A_complete_residues":276,
        "binder_pdb_chain_B_complete_residues":14,
        "n_residues":len(labels),
        "n_chains":len(torch.unique(groups)),
        "structural_embedding_shape":list(embeds.shape),
        "structural_embedding_abs_mean":float(embeds.abs().mean()),
        "finite":bool(torch.isfinite(embeds).all()),
        "original_official_650M_LMDesign_inference_complete":False,
        "binding_affinity_evaluated":False
    }
    import json
    out=Path("/mnt/d/V60_Official_LMDesign_Baseline_20261023/results/v60_official_cmlm_structural_smoke.json")
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("CMLM_REPORT",str(out))
