import json
from pathlib import Path
from interface_esm.data.dataset import read_manifest,write_manifest
root=Path('/mnt/d/ESM2_GATv2_Trained_Audit_20261022')
source=root/'results/oriented_gatv2_source_only_manifest_20261022.json'
d=read_manifest(source);keep=[];excluded=[]
for r in d['payload']['records']:
 ok=all(all(all(a) for a in r[k]['atom_mask']) for k in ('target','binder'))
 if ok:keep.append(r)
 else:excluded.append({'example_id':r['example_id'],'split':r['split'],'reason':'incomplete experimental N/CA/C backbone; no coordinates imputed'})
assert len(keep)==284 and len(excluded)==8
write_manifest(keep,root/'results/oriented_gatv2_qualified_source_manifest_20261022.json',metadata={'parent_manifest_sha256':d['sha256'],'split_assignments':'unchanged from pre-frozen 227/65 split','eligibility':'all target and binder N/CA/C atom masks true','excluded_before_any_training':excluded,'original_val_and_test_excluded':True})
print('QUALIFIED: 222 train / 62 development; 8 pre-training exclusions')
