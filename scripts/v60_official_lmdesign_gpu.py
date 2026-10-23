"""Execute the *original* ByProt LM-Design pretrained 650M checkpoint.

Unlike V59, this script does not recreate the model with a custom tiny adapter.
It imports ByProt's original Designer, original 650M checkpoint/config and
original five-step denoiser. GPU environment with ByProt's pinned dependencies
is required. --check verifies sources and checkpoint packaging without GPU.

Usage:
  python scripts/v60_official_lmdesign_gpu.py --check \
    --byprot /path/to/ByProt --checkpoint-zip /path/to/lm_design_esm2_650m_multichain.zip
  python scripts/v60_official_lmdesign_gpu.py --byprot /path/to/ByProt \
    --checkpoint-zip /path/to/lm_design_esm2_650m_multichain.zip \
    --pdb /path/to/two_chain.pdb --chains A,B --masked-chains B \
    --out /path/to/result.json --iterations 5

This creates no claim of positive binding affinity, and must not be run
on the protected final holdout.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import sys
import zipfile


ZENODO_FILES = {
    "multichain": (
        "lm_design_esm2_650m_multichain.zip",
        "8db9b46447b213c054dcd40f41988228",
        "https://zenodo.org/api/records/10046338/files/"
        "lm_design_esm2_650m_multichain.zip/content",
    ),
    "cath42": (
        "lm_design_esm2_650m.zip",
        "553f32f491f15e0156feec3a6f8195d3",
        "https://zenodo.org/api/records/10046338/files/"
        "lm_design_esm2_650m.zip/content",
    ),
}


def md5_file(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def inspect_references(byprot: Path, archive: Path | None, data: str) -> dict:
    upstream_files = [
        "src/byprot/tasks/fixedbb/designer.py",
        "src/byprot/models/fixedbb/lm_design/esm2_adapter.py",
        "src/byprot/models/fixedbb/lm_design/modules/esm2_adapter.py",
        "README.md",
    ]
    absent = [f for f in upstream_files if not (byprot / f).is_file()]
    if absent:
        raise FileNotFoundError("Missing original ByProt source: " + repr(absent))
    result = {
        "source": "https://github.com/BytedProtein/ByProt",
        "original_code_present": True,
        "method": "original official pre-trained LM-Design 650M",
        "checkpoint_training_set": data,
        "checkpoint_expected_url": ZENODO_FILES[data][2],
        "original_reproduction_evaluated": False,
    }
    if archive is None or not archive.is_file():
        result["checkpoint_status"] = "NOT_DOWNLOADED"
        return result
    if archive.name != ZENODO_FILES[data][0]:
        raise ValueError("Wrong official checkpoint filename for dataset")
    # Guard partial/truncated downloads before asking zipfile to open.
    with zipfile.ZipFile(archive) as z:
        bad=z.testzip()
        if bad is not None:
            raise ValueError("Damaged official ZIP member: "+bad)
        files=[x.filename for x in z.infolist()]
        cfgs=[x for x in files if x.endswith("/.hydra/config.yaml")]
        weights=[x for x in files if x.endswith("/checkpoints/best.ckpt")]
        if len(cfgs)!=1 or len(weights)!=1:
            raise ValueError("Official archive must include exactly one Hydra config and best checkpoint")
        result["members"] = {"config": cfgs[0], "checkpoint": weights[0]}
    digest = md5_file(archive)
    if digest != ZENODO_FILES[data][1]:
        raise ValueError(f"Zenodo MD5 mismatch: got {digest}")
    result["checkpoint_status"] = "VALIDATED_ZENODO_ARCHIVE"
    result["checksum_md5"] = digest
    result["archive_bytes"] = archive.stat().st_size
    return result


def safe_extract(archive: Path, destination: Path) -> Path:
    destination.mkdir(parents=True, exist_ok=True)
    root=destination.resolve()
    with zipfile.ZipFile(archive) as z:
        for item in z.infolist():
            target=(root/item.filename).resolve()
            if not target.is_relative_to(root):
                raise ValueError("Unsafe ZIP entry: "+item.filename)
        configs=[x for x in z.namelist() if x.endswith("/.hydra/config.yaml")]
        if len(configs)!=1:
            raise ValueError("No unique original config")
        config_file=(root/configs[0]).resolve()
        if not config_file.exists():
            z.extractall(root)
    experiment_path=config_file.parent.parent
    if not (experiment_path/"checkpoints/best.ckpt").is_file():
        raise ValueError("Original checkpoint missing after extraction")
    return experiment_path


def run(args):
    root=args.byprot.resolve()
    status=inspect_references(root,args.checkpoint_zip,args.data)
    if args.check:
        print(json.dumps(status,indent=2))
        return
    if status["checkpoint_status"] != "VALIDATED_ZENODO_ARCHIVE":
        raise FileNotFoundError("Official 650M archive missing or unvalidated")
    if args.pdb is None or not args.pdb.is_file():
        raise FileNotFoundError("An input PDB file is required for official inference")
    if args.iterations<1 or args.iterations>10:
        raise ValueError("iterations must be between 1 and 10")
    exp=safe_extract(args.checkpoint_zip, args.extract_dir)
    import torch
    if not torch.cuda.is_available():
        raise RuntimeError("Original 650M evaluation requires an accessible CUDA GPU here")
    os.environ.setdefault("PROJECT_ROOT",str(root))
    sys.path.insert(0,str(root/"src"))
    from byprot.utils.config import compose_config as Cfg
    from byprot.tasks.fixedbb.designer import Designer

    if not any(exp.glob(".hydra/config.yaml")):
        raise AssertionError("Experiment config missing")
    cfg=Cfg(cuda=True,generator=Cfg(max_iter=args.iterations,
             strategy="denoise",temperature=0,eval_sc=False))
    designer=Designer(experiment_path=str(exp),cfg=cfg)
    c=[x.strip() for x in args.chains.split(",") if x.strip()] if args.chains else []
    masked=[x.strip() for x in args.masked_chains.split(",") if x.strip()] if args.masked_chains else None
    designer.set_structure(str(args.pdb),chain_list=c,masked_chain_list=masked)
    with torch.inference_mode():
        result=designer.generate()
    out={
      **status,
      "status":"OFFICIAL_LM_DESIGN_650M_PRETRAINED_PREDICTION",
      "original_reproduction_evaluated":True,
      "original_byprot_architecture":True,
      "source_pdb":str(args.pdb),
      "model_checkpoint_directory":str(exp),
      "iterations":args.iterations,
      "strategy":"denoise",
      "temperature":0,
      "chains":c,
      "masked_chains":masked,
      "generated_sequences":result.output_tokens,
      "binding_affinity_predicted":False,
      "assay_response_predicted":False,
      "comparison_to_V59":"different training data/objective/model scale; do not directly compare raw sequence recovery to interface NLL"
    }
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps({"status":out["status"],
                      "n_generated":len(result.output_tokens),
                      "out":str(args.out)}))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--byprot",required=True,type=Path)
    p.add_argument("--checkpoint-zip",type=Path)
    p.add_argument("--extract-dir",type=Path,default=Path("./official_lmdesign_checkpoint"))
    p.add_argument("--data",choices=tuple(ZENODO_FILES),default="multichain")
    p.add_argument("--pdb",type=Path)
    p.add_argument("--chains",default="")
    p.add_argument("--masked-chains",default="")
    p.add_argument("--iterations",type=int,default=5)
    p.add_argument("--out",type=Path,default=Path("results/v60_official_lmdesign_prediction.json"))
    p.add_argument("--check",action="store_true",help="Check upstream and archive provenance without GPU")
    run(p.parse_args())
