import zipfile,hashlib,sys,torch
from pathlib import Path
p=Path('/mnt/d/V60_Official_LMDesign_Baseline_20261023/external/protein_mpnn_cmlm.zip')
target=p.parent
with zipfile.ZipFile(p) as z:
    if z.testzip() is not None:raise ValueError('Invalid official zip')
    z.extractall(target)
print('MD5',hashlib.md5(p.read_bytes()).hexdigest())
cfg=target/'protein_mpnn_cmlm/.hydra/config.yaml'
print('CONFIG',cfg.read_text()[:4500])
ckpt=target/'protein_mpnn_cmlm/checkpoints/best.ckpt'
d=torch.load(ckpt,map_location='cpu',weights_only=False)
print('ROOT_KEYS',list(d))
print('TENSOR_KEYS',list(d.get('state_dict',{}))[:35])
print('STATE_TENSORS',len(d.get('state_dict',{})))
for m in ('hydra','omegaconf','pytorch_lightning','einops','esm','pyrootutils','torch_geometric','biotite','fairscale'):
    import importlib.util
    print('DEP',m, bool(importlib.util.find_spec(m)))
