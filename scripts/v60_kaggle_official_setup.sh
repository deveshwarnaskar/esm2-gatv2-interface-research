#!/usr/bin/env bash
# Official LM-Design 650M reproducibility recipe for a CUDA GPU notebook.
# IMPORTANT: this file is verified for shell syntax, NOT yet run on GPU.
set -euo pipefail
if ! command -v nvidia-smi >/dev/null 2>&1 || ! nvidia-smi >/dev/null 2>&1; then
  echo "Official 650M LM-Design requires a CUDA GPU runtime; no GPU was detected." >&2
  exit 3
fi
WORK=/kaggle/working/v60_original_lmdesign
mkdir -p "$WORK"
cd "$WORK"
python -m pip install -q 'uv>=0.7'
uv python install 3.9
uv venv "$WORK/.venv" --python 3.9 --seed
source "$WORK/.venv/bin/activate"
python -m pip install -q --upgrade "pip==23.3.2" setuptools wheel
python -m pip install --extra-index-url https://download.pytorch.org/whl/cu113 'torch==1.12.1+cu113'
python -m pip install 'numpy<2' 'pytorch-lightning==1.7.3' 'torchmetrics==0.9.3' 'hydra-core==1.2.0' 'hydra-colorlog==1.2.0' 'omegaconf==2.2.3' 'pyrootutils==1.0.4' 'python-dotenv==1.0.1' 'rich==12.6.0' 'biopython==1.79' 'einops==0.6.1' 'fair-esm==2.0.0' 'fairscale==0.4.13' 'pandas==1.5.3' 'matplotlib==3.7.3' 'biotite==0.37.0' 'tensorboard==2.12.3' 'sh==1.14.3' 'hydra-optuna-sweeper==1.2.0' 'e3nn==0.5.1'
git clone --depth 1 --recursive https://github.com/BytedProtein/ByProt.git
python -m pip install --no-deps -e ./ByProt
python - <<'PY'
import torch
assert torch.cuda.is_available(), "Enable GPU accelerator before official LM-Design evaluation."
print("GPU", torch.cuda.get_device_name(0))
PY
ZIP="$WORK/lm_design_esm2_650m_multichain.zip"
curl -L --fail --retry 4 --retry-delay 4 --output "$ZIP" https://zenodo.org/api/records/10046338/files/lm_design_esm2_650m_multichain.zip/content
echo "8db9b46447b213c054dcd40f41988228  $ZIP" | md5sum -c -
export PROJECT_ROOT="$WORK/ByProt"
export PYTHONPATH="$WORK/ByProt/src"
cd "$WORK"
python - <<'PY'
import zipfile, pathlib, json, torch
from byprot.utils.config import compose_config as Cfg
from byprot.tasks.fixedbb.designer import Designer
root=pathlib.Path("/kaggle/working/v60_original_lmdesign")
archive=root/"lm_design_esm2_650m_multichain.zip"
with zipfile.ZipFile(archive) as z:
    for x in z.namelist():
        if pathlib.PurePosixPath(x).is_absolute() or ".." in pathlib.PurePosixPath(x).parts:
            raise ValueError("Unsafe archive entry")
    configs=[x for x in z.namelist() if x.endswith("/.hydra/config.yaml")]
    assert len(configs)==1,configs
    z.extractall(root/"model")
experiment=(root/"model"/configs[0]).parent.parent
assert (experiment/"checkpoints/best.ckpt").is_file()
cfg=Cfg(cuda=True,generator=Cfg(max_iter=5,strategy="denoise",temperature=0,eval_sc=False))
designer=Designer(experiment_path=str(experiment),cfg=cfg)
designer.set_structure(str(root/"ByProt/examples/3uat.pdb"))
with torch.inference_mode():
    result=designer.generate()
data={"status":"OFFICIAL_LMDESIGN_650M_PRETRAINED_EVALUATION","source":"BytedProtein/ByProt","model":"ESM2 650M multichain pretrained","iterations":5,"pdb":"3uat.pdb","generated_sequences":result.output_tokens,"affinity_predicted":False}
(root/"official_smoke.json").write_text(json.dumps(data,indent=2))
print("OFFICIAL_SMOKE_COMPLETE",len(result.output_tokens))
PY
