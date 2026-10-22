"""Controlled training audit; historical development data, no novelty/design claim."""
import argparse, copy, hashlib, json, math, random, time
from pathlib import Path
from dataclasses import replace
import numpy as np
import torch
from interface_esm.model import load_small_esm2
from interface_esm.adapter import CrossInterfaceAdapter
from interface_esm.graph import InterfaceGraph
from interface_esm.oriented_graph import build_oriented_interface_graph
from interface_esm.data.dataset import ComplexDataset
from interface_esm.objectives import masked_loss
from interface_esm.evaluation.metrics import score

def atomic_json(path, value):
    tmp=path.with_suffix(".tmp")
    tmp.write_text(json.dumps(value,indent=2,allow_nan=False)+"\n")
    tmp.replace(path)

def forward(model, adapter, sample, target, graph):
    def hook(module, inputs, output):
        states, attention=output
        updated=adapter(states[1:-1,0],target,graph)
        return torch.cat((states[:1],updated[:,None,:],states[-1:]),0),attention
    handle=model.layers[2].register_forward_hook(hook)
    try: return model(sample.example.binder_tokens)["logits"]
    finally: handle.remove()

def run(args):
    torch.set_num_threads(2)
    root=args.repo; out=root/"results/oriented_gatv2_source_only_20261022"
    out.mkdir(parents=True,exist_ok=True)
    protocol=json.loads((root/"configs/oriented_gatv2_source_only_20261022.json").read_text())
    model,alpha=load_small_esm2()
    model.requires_grad_(False).eval()
    tr=ComplexDataset(root/"results/oriented_gatv2_source_only_manifest_20261022.json","train",alpha,mask_seed=2026)
    va=ComplexDataset(root/"results/oriented_gatv2_source_only_manifest_20261022.json","val",alpha,mask_seed=2026)
    assert len(tr)+len(va)==292 and len(tr)>0 and len(va)>=64
    # No test Dataset is constructed and no test forward is called.
    cache={}; oriented={}
    for ds in (tr,va):
        for i,pair in enumerate(ds.pairs):
            s=ds[i]; x=s.example
            with torch.no_grad():
                cache[s.example_id]=model(x.target_tokens,repr_layers=[3])["representations"][3][0,1:-1]
            if not (pair.target.atom_mask.all() and pair.binder.atom_mask.all()):
                raise ValueError("incomplete backbone: do not invent coordinates")
            g=build_oriented_interface_graph(pair.target.backbone,pair.binder.backbone)
            assert torch.equal(g.edge_index,x.graph.edge_index)
            oriented[s.example_id]=g
    manifest_sha=hashlib.sha256((root/"results/oriented_gatv2_source_only_manifest_20261022.json").read_bytes()).hexdigest()
    def evaluate(adapter,arm,shuffle=False):
        rows=[]
        with torch.no_grad():
            for i in range(len(va)):
                s=va[i]; x=s.example
                if adapter is None:
                    logits=model(x.binder_tokens)["logits"]
                else:
                    g=x.graph if arm=="distance_gatv2" else oriented[s.example_id]
                    t=cache[s.example_id]
                    if shuffle:
                        # Permute target identities relative to fixed geometry/degrees.
                        gen=torch.Generator().manual_seed(91001+i)
                        t=t[torch.randperm(len(t),generator=gen)]
                    logits=forward(model,adapter,s,t,g)
                z=score(logits,x.labels,x.mask,alpha)
                rows.append(dict(example_id=s.example_id,family=s.family,**z))
        return rows
    baseline=evaluate(None,None)
    result=dict(status="RUNNING",protocol=protocol,manifest_file_sha256=manifest_sha,
        train_examples=len(tr),validation_examples=len(va),
        validation_role="train-derived family-component development; historical train examples, not independent confirmation",
        final_holdout_scored=False, baseline=baseline,runs=[])
    atomic_json(out/"results.json",result)
    print(json.dumps({"phase":"baseline_complete","nll":np.mean([r["nll"] for r in baseline])}),flush=True)
    for seed in protocol["seeds"]:
        for arm in protocol["arms"]:
            start=time.time()
            torch.manual_seed(seed);random.seed(seed);np.random.seed(seed)
            dim=16 if arm=="distance_gatv2" else 31
            attn="mean" if arm=="oriented_mean" else "gatv2"
            adapter=CrossInterfaceAdapter(model.embed_dim,edge_dim=dim,hidden_dim=64,attention=attn)
            opt=torch.optim.AdamW(adapter.parameters(),lr=protocol["lr"],weight_decay=.01)
            history=[]
            for epoch in range(protocol["epochs"]):
                tr.epoch=epoch; losses=[]
                order=torch.randperm(len(tr),generator=torch.Generator().manual_seed(seed+epoch)).tolist()
                for idx in order:
                    s=tr[idx];x=s.example
                    g=x.graph if arm=="distance_gatv2" else oriented[s.example_id]
                    opt.zero_grad(set_to_none=True)
                    logits=forward(model,adapter,s,cache[s.example_id],g)
                    loss=masked_loss(logits,x.labels,x.mask)
                    if not torch.isfinite(loss):raise ValueError("nonfinite loss")
                    loss.backward()
                    torch.nn.utils.clip_grad_norm_(adapter.parameters(),1.,error_if_nonfinite=True)
                    opt.step();losses.append(float(loss.detach()))
                entry=dict(epoch=epoch+1,train_mean_nll=float(np.mean(losses)),gate=float(adapter.gate.detach()))
                history.append(entry)
                print(json.dumps(dict(seed=seed,arm=arm,**entry)),flush=True)
            # Fixed final epoch: never choose checkpoint using validation labels.
            rows=evaluate(adapter,arm); shuffled=evaluate(adapter,arm,shuffle=True)
            delta=float(np.mean([a["nll"]-b["nll"] for a,b in zip(rows,baseline)]))
            checkpoint=out/f"{arm}_seed{seed}.pt"
            torch.save(dict(adapter=adapter.state_dict(),protocol=protocol,seed=seed,arm=arm),checkpoint)
            run=dict(seed=seed,arm=arm,rows=rows,shuffled_target_rows=shuffled,
                delta_nll_vs_esm2=delta,history=history,seconds=time.time()-start,
                trainable_parameters=sum(p.numel() for p in adapter.parameters()),
                checkpoint=checkpoint.name)
            result["runs"].append(run);atomic_json(out/"results.json",result)
            print(json.dumps(dict(phase="run_complete",seed=seed,arm=arm,delta_nll=delta,seconds=run["seconds"])),flush=True)
            del adapter,opt
    result["status"]="COMPLETE"
    result["interpretation"]="Development masked-token reconstruction only. No mutation-effect, binding, independent-test, novelty or de novo success claim."
    atomic_json(out/"results.json",result)
    print("COMPLETE",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--repo",type=Path,required=True)
    run(p.parse_args())
