"""Official PST 8M structure-only checkpoint on fixed independent masks.

This is a descriptive external baseline trained by its authors on ~542k
AlphaFold structures, not an equal-budget successor. It sees the binder
intrachain CA graph and the same masked binder tokens, never target pose.
"""
import argparse
import hashlib
import json
from pathlib import Path
import torch
from torch_geometric.data import Data
from pst.esm2 import PST
from interface_esm.data.dataset import canonical_json, read_manifest
from interface_esm.training.diagnostic import DiagnosisConfig, DiagnosticDataset
from interface_esm.evaluation.metrics import score, aggregate, paired_difference
from interface_esm.diagnostic_model import diagnostic_graph

MANIFEST_SHA='6ea050c2526f925a793e0f11b9262b41ab5c8c2cba6bbfe455c848cb5640fe3b'
PST_COMMIT='57d9dcd8200900504a19de459450e137867262d7'
EXCLUDE={'rcsb_10VB','rcsb_8SE7','rcsb_8VSR','rcsb_9H1N','rcsb_9W3A'}


def run(manifest, archived_scores, output):
    doc=read_manifest(manifest)
    assert doc['sha256']==MANIFEST_SHA and len(doc['payload']['records'])==64
    old=json.loads(Path(archived_scores).read_text())
    assert old['independent_manifest_sha256']==MANIFEST_SHA
    base=old['baseline']['rows']
    indexed={r['example_id']:r for r in base}
    assert len(indexed)==64
    torch.set_num_threads(1)
    checkpoint=Path('pst_t6_so.pt')
    model,cfg=PST.from_pretrained_url('pst_t6_so',checkpoint,map_location='cpu',weights_only=False)
    model.eval()
    assert model.embed_dim==320 and len(model.layers)==6
    alphabet=model.alphabet
    dataset=DiagnosticDataset(manifest,'val',alphabet,DiagnosisConfig(factorized_mode='intra',
        geometry='ca',connectivity='8',mask_seed=49317,mask_fraction=.15))
    rows=[]
    with torch.no_grad():
        for i in range(len(dataset)):
            sample=dataset[i]
            pair=dataset.pairs[i]
            x=sample.example
            edge=diagnostic_graph(pair.binder,pair.binder,'8','ca',intra=True).edge_index + 1
            tokens=x.binder_tokens[0]
            data=Data(x=tokens,edge_index=edge,edge_attr=None,
                      batch=torch.zeros(len(tokens),dtype=torch.long),
                      ptr=torch.tensor([0,len(tokens)],dtype=torch.long))
            logits=model(data).unsqueeze(0)
            positions=x.mask.nonzero().flatten().tolist()
            ref=indexed[sample.example_id]
            assert positions==ref['positions'] and sample.family==ref['family']
            result=score(logits,x.labels,x.mask,alphabet)
            rows.append(dict(example_id=sample.example_id,family=sample.family,
                             positions=positions,**result))
            print(sample.example_id,round(result['nll'],5),flush=True)
    full=aggregate(rows)
    contrast=paired_difference(rows,base)
    b59=[r for r in base if r['example_id'] not in EXCLUDE]
    p59=[r for r in rows if r['example_id'] not in EXCLUDE]
    report={'schema':1,'manifest_sha256':MANIFEST_SHA,'pst_upstream_commit':PST_COMMIT,
            'pst_checkpoint_sha256':hashlib.sha256(checkpoint.read_bytes()).hexdigest(),
            'model_name':'pst_t6_so','checkpoint_training':'official structural-only PST, ~542k AlphaFold SwissProt proteins',
            'comparison_limit':'external training data and model parameters differ; possible homolog overlap; native masked reconstruction only',
            'original_holdout_scored':False,'rows':rows,'full64':full,'paired64_vs_esm':contrast,
            'family59':aggregate(p59),'paired59_vs_esm':paired_difference(p59,b59)}
    Path(output).write_text(canonical_json(report)+'\n')
    print(canonical_json({'pst64':full['family_macro']['nll'],
          'paired64':contrast['delta_nll'],'ci64':contrast['ci95'],
          'pst59':report['family59']['family_macro']['nll'],
          'paired59':report['paired59_vs_esm']['delta_nll'],
          'ci59':report['paired59_vs_esm']['ci95']}))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('manifest');p.add_argument('archived_scores');p.add_argument('output')
    a=p.parse_args();run(a.manifest,a.archived_scores,a.output)
