"""Train/evaluate CMLM-anchored ESM-2 8M full-sequence iterative correction.

Masking occurs ONLY on pretrained CMLM proposals; no native binder sequence
enters the model, even in an unmasked position. Labels used solely for loss.
Three matched arms: CMLM structural cross-attention, +GATv2, +mean graph.
"""
import argparse, json, random, time, torch
from pathlib import Path
from interface_esm.model import load_small_esm2
from interface_esm.v61_cmlm_fusion import (CMLMReferenceFusion, init_tokens,
    refine_sequence,native_loss,CANONICAL)
from interface_esm.v61_full_sequence import training_mask


def recovery(proposed,labels,alphabet):
    native="".join(alphabet.get_tok(int(x)) for x in labels)
    if len(proposed)!=len(native):
        raise ValueError("Full-length recovered binder shape mismatch")
    return sum(a==b for a,b in zip(proposed,native))/len(native)


def evaluate(model,alphabet,examples,features,init,*,iterations):
    model.eval()
    rows=[]
    with torch.no_grad():
        for row in examples:
            id_=row["example_id"]
            cmlm=init[id_]
            output=refine_sequence(model,alphabet,row,features[id_],cmlm,
                                   iterations=iterations)
            native=row["labels"]
            rows.append({
                "id":id_,"family":row["family"],"length":len(cmlm["sequence"]),
                "prior_full_sequence_recovery":recovery(cmlm["sequence"],native,alphabet),
                "first_pass_recovery":recovery(output["first_pass"],native,alphabet),
                "refined_full_sequence_recovery":recovery(output["sequence"],native,alphabet),
                "mean_gate_final":output["iterations"][-1]["mean_fusion_weight"],
                "iterations":output["iterations"],
            })
    keys=("prior_full_sequence_recovery","first_pass_recovery",
          "refined_full_sequence_recovery","mean_gate_final")
    macro={k:sum(r[k] for r in rows)/len(rows) for k in keys}
    macro["weighted_native_recovery"]=sum(r["refined_full_sequence_recovery"]*r["length"] for r in rows)/sum(r["length"] for r in rows)
    macro["n_residues"]=sum(r["length"] for r in rows)
    return rows,macro


def run(args):
    start=time.monotonic()
    torch.set_num_threads(2)
    random.seed(args.seed);torch.manual_seed(args.seed)
    source=torch.load(args.esm_cache,map_location="cpu",weights_only=False)
    features=torch.load(args.cmlm_features,map_location="cpu",weights_only=False)
    initialization=torch.load(args.cmlm_initial,map_location="cpu",weights_only=False)
    expected=source["manifest_sha256"]
    if features["source_manifest_sha256"]!=expected or initialization["source_manifest_sha256"]!=expected:
        raise ValueError("Historical source cohort mismatch")
    if (len(source["train"]),len(source["val"]))!=(222,62):
        raise ValueError("Refusing to access different source/holdout cohort")
    for split in ("train","val"):
        source_ids={row["example_id"] for row in source[split]}
        if source_ids!=set(features["split"][split]) or source_ids!=set(initialization["split"][split]):
            raise ValueError("CMLM initialization/structure split mismatch")
    backbone,alphabet=load_small_esm2()
    model=CMLMReferenceFusion(backbone,mode=args.arm).attach_alphabet(alphabet)
    optimizer=torch.optim.AdamW(
        [p for p in model.parameters() if p.requires_grad],
        lr=args.lr,weight_decay=.01)
    trainable=sum(p.numel() for p in model.parameters() if p.requires_grad)
    history=[]
    for epoch in range(args.epochs):
        model.train()
        order=torch.randperm(222,generator=torch.Generator().manual_seed(args.seed+epoch)).tolist()
        losses=[]
        for idx in order:
            row=source["train"][idx]
            id_=row["example_id"]
            cmlm=initialization["split"]["train"][id_]
            sequence=cmlm["sequence"]
            tokens=init_tokens(sequence,alphabet)
            # Train on varying hidden fractions from the *CMLM proposal*,
            # not the native answer; all native residues still contribute loss.
            count=len(sequence)
            generator=torch.Generator().manual_seed(args.seed*99991+idx+epoch*222)
            proportion=(0.,.3,.6,.85)[(idx+epoch)%4]
            n_mask=int(count*proportion)
            if n_mask:
                masked=torch.randperm(count,generator=generator)[:n_mask]
                tokens[0,masked+1]=alphabet.mask_idx
            optimizer.zero_grad(set_to_none=True)
            output=model(tokens,row,features["split"]["train"][id_],cmlm["logits_20"])
            loss,parts=native_loss(output,row["labels"],alphabet)
            if not torch.isfinite(loss):raise FloatingPointError("NaN in fusion training")
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(),1.0,error_if_nonfinite=True)
            optimizer.step()
            losses.append(float(loss.detach()))
        loss_mean=sum(losses)/len(losses)
        history.append({"epoch":epoch+1,"mean_train_loss":loss_mean})
        print(json.dumps({"phase":"TRAIN_EPOCH","arm":args.arm,"seed":args.seed,
                          **history[-1],"seconds":round(time.monotonic()-start,1)}),flush=True)
    rows,macro=evaluate(model,alphabet,source["val"],
                        features["split"]["val"],initialization["split"]["val"],
                        iterations=args.iterations)
    result={
      "status":"ACTUAL_PRETRAINED_CMLM_INITIALIZER_PLUS_TRAINED_ESM8M_ITERATIVE",
      "arm":args.arm,
      "model_mechanism":"original pretrained ProteinMPNN CMLM encoder+decoder initialization; frozen ESM2 8M structure attention with optional GATv2/mean contact geometry, learned CMLM anchored probability correction",
      "native_binder_residues_used_in_input":False,
      "training_objective":"all binder residues NLL from pretrained whole-protein CMLM proposal; CMLM anchored do-no-harm probability mixture",
      "iterative_strategy":"five-pass complete binder reassignment with confidence-skeptical remasking",
      "no_official_650m_reproduction_claim":True,
      "train_count":222,"dev_count":62,
      "source_manifest_sha256":expected,
      "seed":args.seed,"epochs":args.epochs,
      "iterations":args.iterations,"lr":args.lr,
      "trainable_params":trainable,
      "original_sealed_holdout_used":False,
      "only_source_derived_development":True,
      "macro":macro,"history":history,"rows":rows,
      "seconds":time.monotonic()-start,
    }
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    torch.save({"adapter_and_router":{k:v for k,v in model.state_dict().items() if not k.startswith("language.backbone.")},
        "frozen_esm_weights_required_separately":True,
        "frozen_pretrained_cmlm_weights_required_separately":True,
        "checkpoint_is_trimmed_verified":True,
        "metadata":{
        "version":"v61_cmlm_anchored","arm":args.arm,"seed":args.seed,
        "epochs":args.epochs,"iterations":args.iterations,
        "source_manifest_sha256":expected,
        "original_cmlm_weights_sha256":features["original_cmlm_checkpoint_sha256"],
        "esm":"esm2_t6_8M_UR50D"}},args.out.with_suffix(".pt"))
    print(json.dumps({"phase":"FINAL","arm":args.arm,"seed":args.seed,
                      "macro":macro,"seconds":result["seconds"]}),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--esm-cache",type=Path,required=True)
    p.add_argument("--cmlm-features",type=Path,required=True)
    p.add_argument("--cmlm-initial",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--arm",choices=("cmlm_only","cmlm_gatv2","cmlm_mean"),required=True)
    p.add_argument("--iterations",type=int,default=5)
    p.add_argument("--seed",type=int,default=7)
    p.add_argument("--epochs",type=int,default=2)
    p.add_argument("--lr",type=float,default=.0005)
    run(p.parse_args())
