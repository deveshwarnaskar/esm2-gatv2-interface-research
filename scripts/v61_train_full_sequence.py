"""V61 full-binder denoising trainer: actual official pretrained CMLM + ESM2 8M.

Three matched arms:
  cmlm_only : pretrained CMLM structural keys + ESM2 final-layer adapter
  cmlm_gatv2: target-binder GATv2 on pretrained CMLM keys
  cmlm_mean : same architectural pathway, simpler mean-aggregation

Trains on masked positions distributed across EVERY binder residue, including
full (100%) masking. Evaluates from 100% unknown binder using five successive
ESM passes with shrinking low-confidence remasking (real complete sequence).
No held-out final test, experimental mutation-response or affinity labels.
"""
from __future__ import annotations
import argparse, json, random, time
from pathlib import Path
import torch
from interface_esm.model import load_small_esm2
from interface_esm.v59_lmdesign_adapter import LMDesignScaledAdapter,LMDesignScaledESM
from interface_esm.v61_full_sequence import (training_mask,masked_train_loss,
   final_logits, refined_full_sequence, full_reconstruction_metrics,
   start_full_mask)


def evaluate(model,alphabet,examples,structures,*,mode,steps=5):
    model.eval()
    rows=[]
    torch.set_grad_enabled(False)
    try:
        for row in examples:
            s=structures[row["example_id"]]
            seq=refined_full_sequence(model,alphabet,row,s,
                                      mode=mode,iterations=steps)
            native=row["labels"]
            rows.append({
                "id":row["example_id"],"family":row["family"],
                "length":int(native.numel()),
                "interface_residue_count":int(row["mask"].sum()),
                "full_sequence_recovery":full_reconstruction_metrics(
                     seq["sequence_tokens"],native),
                "one_step_full_mask_recovery":full_reconstruction_metrics(
                     seq["first_pass_tokens"],native),
                "interface_recovery":float((
                    seq["sequence_tokens"][row["mask"]]==
                    native[row["mask"]]).float().mean()),
                "complete_binder_predictions":int(seq["sequence_tokens"].numel()),
                "mean_final_iteration_confidence":seq["trace"][-1]["confidence_mean"],
                "mutations_vs_native":int((seq["sequence_tokens"]!=native).sum()),
                "trace":seq["trace"],
            })
    finally:
        torch.set_grad_enabled(True)
    return rows


def summarize(rows):
    return {
        "macro_full_sequence_recovery":sum(r["full_sequence_recovery"] for r in rows)/len(rows),
        "macro_one_step_full_mask_recovery":sum(r["one_step_full_mask_recovery"] for r in rows)/len(rows),
        "macro_interface_recovery":sum(r["interface_recovery"] for r in rows)/len(rows),
        "residue_weighted_full_recovery":sum(r["full_sequence_recovery"]*r["length"] for r in rows)/
                                          sum(r["length"] for r in rows),
        "total_residues_predicted":sum(r["length"] for r in rows),
    }


def run(args):
    t=time.monotonic()
    torch.set_num_threads(2)
    random.seed(args.seed);torch.manual_seed(args.seed)
    source=torch.load(args.esm_cache,map_location="cpu",weights_only=False)
    structure=torch.load(args.cmlm_cache,map_location="cpu",weights_only=False)
    if source["manifest_sha256"]!=structure["source_manifest_sha256"]:
        raise ValueError("No source split match")
    if (len(source["train"]),len(source["val"]))!=(222,62):
        raise ValueError("Expected frozen source-only 222/62 split")
    if any(r["example_id"] not in structure["split"][sp] for sp in ("train","val")
           for r in source[sp]):
        raise ValueError("Missing official CMLM structural features")
    backbone,alphabet=load_small_esm2()
    backbone.eval()
    graph_mode=args.arm!="cmlm_only"
    adapter=LMDesignScaledAdapter(
        backbone.embed_dim,struct_dim=128,use_graph=graph_mode,
        attention="mean" if args.arm=="cmlm_mean" else "gatv2",
        graph_position="structure",max_relative_change=.15)
    net=LMDesignScaledESM(backbone,adapter)
    optim=torch.optim.AdamW(adapter.parameters(),lr=args.lr,weight_decay=.01)
    hist=[]
    for epoch in range(args.epochs):
        net.train()
        order=torch.randperm(222,generator=torch.Generator().manual_seed(
            args.seed+epoch)).tolist()
        loss_values=[]
        for idx in order:
            row=source["train"][idx]
            s=structure["split"]["train"][row["example_id"]]
            tokens,mask=training_mask(row["labels"],alphabet,seed=args.seed,index=idx,epoch=epoch)
            optim.zero_grad(set_to_none=True)
            with torch.no_grad():
                base=backbone(tokens)["logits"].detach()
            fused=final_logits(net,tokens,row,s,mode=args.arm)
            loss,_=masked_train_loss(fused,base,row["labels"],mask)
            if not torch.isfinite(loss):raise FloatingPointError("Nonfinite CMLM+ESM loss")
            loss.backward()
            torch.nn.utils.clip_grad_norm_(adapter.parameters(),1.0,error_if_nonfinite=True)
            optim.step()
            loss_values.append(float(loss.detach()))
        print(json.dumps({"phase":"trained_epoch","arm":args.arm,"seed":args.seed,
            "epoch":epoch+1,"mean_train_loss":sum(loss_values)/len(loss_values),
            "seconds":round(time.monotonic()-t,2)}),flush=True)
        hist.append({"epoch":epoch+1,"train_loss":sum(loss_values)/len(loss_values)})
    development=evaluate(net,alphabet,source["val"],structure["split"]["val"],
                          mode=args.arm,steps=args.iterations)
    metric=summarize(development)
    out={
       "status":"V61_TRAINED_WHOLE_BINDER_MASK_PREDICT_ON_SOURCE_DERIVED_DEV",
       "architecture":"Official original pretrained ProteinMPNN-CMLM encoder plus frozen original ESM-2 8M + structural cross-attention",
       "structural_gatv2_on_pretrained_cmlm_keys":args.arm=="cmlm_gatv2",
       "attention_type":args.arm,
       "training_mask_fraction_schedule":[1.0,0.6,0.3],
       "masking_covers_all_binder_residues_not_just_interface":True,
       "decoding":"fully masked binder; repeated whole-sequence predicted amino acid reassignment and confidence remasking",
       "original_lmdesign_decoder_used":False,
       "original_cmlm_decoder_used_for_initialization":False,
       "exact_650m_reproduction":False,
       "original_cmlm_weights_sha256":structure["original_cmlm_checkpoint_sha256"],
       "source_manifest_sha256":source["manifest_sha256"],
       "split":"PINDER 2024-02 original TRAIN-derived 222 fit / 62 repeated development; not independent holdout",
       "train_count":222,"dev_count":62,
       "iterations":args.iterations,"seed":args.seed,"epochs":args.epochs,
       "trainable_parameters":sum(p.numel() for p in adapter.parameters()),
       "final_holdout_accessed":False,
       "no_binding_affinity_validation":True,
       "means":metric,"history":hist,"per_complex":development,
       "elapsed_sec":time.monotonic()-t
    }
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    torch.save({
        "adapter":adapter.state_dict(),
        "metadata":{
           "arch":"v61_fullbinder_original_cmlm_esm8m",
           "arm":args.arm,
           "seed":args.seed,
           "iterations":args.iterations,
           "source_manifest_sha256":source["manifest_sha256"],
           "cmlm_weights_sha256":structure["original_cmlm_checkpoint_sha256"],
           "esm":"esm2_t6_8M_UR50D",
           "cap":.15,
        }
    },args.out.with_suffix(".pt"))
    print(json.dumps({"phase":"FINAL","arm":args.arm,"seed":args.seed,
                      "seconds":out["elapsed_sec"],"means":metric}),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--esm-cache",type=Path,required=True)
    p.add_argument("--cmlm-cache",type=Path,required=True)
    p.add_argument("--arm",choices=("cmlm_only","cmlm_gatv2","cmlm_mean"),required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--seed",type=int,default=7)
    p.add_argument("--epochs",type=int,default=2)
    p.add_argument("--iterations",type=int,default=5)
    p.add_argument("--lr",type=float,default=.0005)
    run(p.parse_args())
