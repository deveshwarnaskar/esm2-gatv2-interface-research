"""Reproducible zero-shot masked-residue design sanity benchmark (public pilot validation only).
No experimental response values; no final holdout. Random/untrained adapters are NOT design claims.
"""
import argparse, json, math, torch
from pathlib import Path
from interface_esm.oriented_graph import build_oriented_interface_graph
from interface_esm.evidence_conditioned_adapter import EvidenceConditionedGATv2
from interface_esm.v49_internal_adapter import V49ConditionedInterfaceESM

def run(repo, out):
    import esm
    torch.manual_seed(5301)
    torch.set_num_threads(2)
    records=json.loads((repo/'results/pilot_manifest.json').read_text())['payload']['records']
    val=[r for r in records if r['split']=='val']
    assert len(val)==5
    model,alphabet=esm.pretrained.esm2_t6_8M_UR50D()
    model.eval()
    adapter=EvidenceConditionedGATv2(model.embed_dim,edge_dim=31)
    wrapper=V49ConditionedInterfaceESM(model,adapter,after_layer=3)
    wrapper.eval()
    converter=alphabet.get_batch_converter()
    outputs=[]
    with torch.no_grad():
        for r in val:
            b=r['binder'];t=r['target']
            bb=torch.tensor(b['backbone'],dtype=torch.float32)
            tb=torch.tensor(t['backbone'],dtype=torch.float32)
            assert bool(torch.tensor(b['atom_mask']).all()) and bool(torch.tensor(t['atom_mask']).all())
            graph=build_oriented_interface_graph(tb,bb)
            _,_,bt=converter([('binder',b['sequence'])]);_,_,tt=converter([('target',t['sequence'])])
            assert len(b['sequence'])==graph.n_binder
            # deterministic position sample; native WT is masked; never pass response evidence
            g=torch.Generator().manual_seed(5301+len(b['sequence']))
            chosen=torch.randperm(len(b['sequence']),generator=g)[:min(12,len(b['sequence']))].sort().values
            masked=bt.clone(); masked[0,chosen+1]=alphabet.mask_idx
            native=model(masked)['logits'][0,chosen+1]
            conditioned=wrapper(masked,tt,graph,None)[0,chosen+1]
            labels=bt[0,chosen+1]
            logp=native.log_softmax(-1); logq=conditioned.log_softmax(-1)
            nll=float(-logp.gather(-1,labels[:,None]).mean())
            cnll=float(-logq.gather(-1,labels[:,None]).mean())
            outputs.append({'example_id':r['example_id'],'positions':len(chosen),'contacts':int(graph.edge_index.shape[1]),'esm2_nll':nll,'v52_untrained_zero_gate_nll':cnll,'esm2_recovery':float((native.argmax(-1)==labels).float().mean()),'v52_recovery':float((conditioned.argmax(-1)==labels).float().mean()),'max_logit_delta':float((native-conditioned).abs().max())})
    result={'claim':'zero-shot software and masked-token baseline only; NOT design improvement','model':'official ESM-2 8M','data':'historical PINDER pilot validation, original sealed holdout untouched','response_evidence':'none','training':'none','examples':outputs,'mean_esm2_nll':sum(x['esm2_nll'] for x in outputs)/len(outputs),'mean_v52_nll':sum(x['v52_untrained_zero_gate_nll'] for x in outputs)/len(outputs)}
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--repo',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();run(a.repo,a.out)
