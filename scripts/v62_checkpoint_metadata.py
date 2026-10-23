"""Record architecture/inference metadata for already trained V62 checkpoints.

Does not change model parameters. Uses filename and matching JSON provenance,
then validates no tensor byte values changed.
"""
import hashlib,json,torch
from pathlib import Path
root=Path("/mnt/d/V62_FusionGate_CausalAudit_20261024/results")
updated=[]
for path in sorted(root.glob("v62_*_seed*.pt")):
    json_path=path.with_suffix(".json")
    if not json_path.exists():continue
    obj=json.loads(json_path.read_text())
    if not (obj.get("status")=="V62_TRAINED_STRONGER_GATE_SOURCE_DERIVED_DEVELOPMENT_ONLY"):
        raise ValueError("Unexpected V62 result")
    checkpoint=torch.load(path,map_location="cpu",weights_only=False)
    metadata=checkpoint["metadata"]
    cutoff=12. if path.name.startswith("v62_12A_") else 8.
    layer=3 if "_midlayer_" in path.name else 6
    if obj.get("after_layer",6) != layer:raise ValueError("Layer mismatch")
    if metadata["arm"]!=obj["arm"] or metadata["seed"]!=obj["seed"]:
        raise ValueError("Different arm/seed")
    unchanged={k:hashlib.sha256(v.detach().cpu().numpy().tobytes()).hexdigest()
               for k,v in checkpoint["adapter_and_router"].items()}
    metadata.update({"after_layer":layer,"graph_cutoff_A":cutoff,
       "v62_interface_gate_training":True,
       "no_original_final_holdout":True})
    dest=path.with_suffix(".new")
    torch.save(checkpoint,dest)
    check=torch.load(dest,map_location="cpu",weights_only=False)
    assert unchanged=={k:hashlib.sha256(v.detach().cpu().numpy().tobytes()).hexdigest()
               for k,v in check["adapter_and_router"].items()}
    dest.replace(path)
    updated.append({"file":path.name,"after_layer":layer,"graph_cutoff_A":cutoff,
                    "model_params_unchanged":True})
(root/"v62_checkpoint_metadata_manifest.json").write_text(json.dumps(updated,indent=2)+"\n")
print(json.dumps(updated,indent=2))
