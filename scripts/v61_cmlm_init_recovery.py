import torch,json
from pathlib import Path
p=Path('/mnt/d/V61_CMLM_ESM8M_FullSequence_20261023/results/v61_original_cmlm_initial_sequences.pt')
d=torch.load(p,map_location='cpu',weights_only=False)
s=torch.load('/mnt/d/V56_CURA_Interface_20261023/results/v56_large_esm_cache.pt',map_location='cpu',weights_only=False)
import esm
alphabet=esm.Alphabet.from_architecture('ESM-1b')
metrics=[]
for row in s['val']:
    pred=d['split']['val'][row['example_id']]['sequence']
    native=''.join(alphabet.get_tok(int(x)) for x in row['labels'])
    metrics.append(sum(x==y for x,y in zip(pred,native))/len(native))
print(json.dumps({'status':'ORIGINAL_CMLM_PRETRAINED_INITIAL_SEQUENCES','n_development':len(metrics),'macro_native_recovery':sum(metrics)/len(metrics),'min':min(metrics),'max':max(metrics),'n_train':len(d['split']['train']),'n_val':len(d['split']['val'])}))
