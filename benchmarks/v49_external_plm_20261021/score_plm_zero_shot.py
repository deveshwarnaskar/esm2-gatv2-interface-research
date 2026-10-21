#!/usr/bin/env python3
"""Frozen-construct protein LM masked-marginal mutation scores.
For JUN/bZIP publicly measured 62-aa construct. No experimental outcomes used.
Writes a sequence-only reference for later separate evaluation, NOT a trained
partner-aware predictor or a matched-data-budget comparison.
"""
from __future__ import annotations
import argparse, csv, hashlib, json, os, time
from pathlib import Path
from collections import defaultdict

def sha256(p):
    h=hashlib.sha256()
    with open(p,"rb") as fh:
        for chunk in iter(lambda: fh.read(1<<20),b""):
            h.update(chunk)
    return h.hexdigest()

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--model",choices=["esm2-8m","esm2-35m","esm2-150m","esmc-300m"],required=True)
    p.add_argument("--input-dir",type=Path,required=True)
    p.add_argument("--out-dir",type=Path,required=True)
    a=p.parse_args()
    os.environ.setdefault("TOKENIZERS_PARALLELISM","false")
    os.environ.setdefault("HF_HUB_DISABLE_TELEMETRY","1")
    # Minimize CPU interference with the user's other tasks.
    os.environ.setdefault("OMP_NUM_THREADS","3")
    import torch
    torch.set_num_threads(3)
    torch.set_grad_enabled(False)
    a.out_dir.mkdir(parents=True,exist_ok=True)
    fasta=(a.input_dir/"jun_bzip_wt.fasta").read_text().splitlines()
    assert fasta[0].startswith(">JUN_bZIP_frozen_")
    seq="".join(fasta[1:]).strip().upper()
    assert len(seq)==62
    meta=json.loads((a.input_dir/"jun_mutation_metadata.json").read_text())
    assert hashlib.sha256(seq.encode()).hexdigest()==meta["sequence_sha256"]
    rows=list(csv.DictReader((a.input_dir/"jun_mutation_keys.csv").open(newline="")))
    assert len(rows)==294
    keys=[]
    for r in rows:
        pos=int(r["position"])
        wild=r["wildtype"].strip().upper()
        mut=r["mutant"].strip().upper()
        assert seq[pos-1]==wild and wild!=mut
        keys.append((pos,wild,mut))
    positions=sorted({p for p,_,_ in keys})
    assert len(positions)==29
    model_sha=""
    repo=""
    started=time.time()
    if a.model.startswith("esm2-"):
        from huggingface_hub import HfApi
        from transformers import AutoModelForMaskedLM, AutoTokenizer
        repos={
            "esm2-8m":"facebook/esm2_t6_8M_UR50D",
            "esm2-35m":"facebook/esm2_t12_35M_UR50D",
            "esm2-150m":"facebook/esm2_t30_150M_UR50D",
        }
        repo=repos[a.model]
        model_sha=HfApi().model_info(repo).sha
        print("CHECKPOINT",repo,"SHA",model_sha,flush=True)
        tokenizer=AutoTokenizer.from_pretrained(repo,revision=model_sha)
        model=AutoModelForMaskedLM.from_pretrained(repo,revision=model_sha).eval().cpu()
    else:
        from esm.models.esmc import EsmcForMaskedLM,EsmcTokenizer
        repo="biohub/ESMC-300M"
        model_sha="a59b831785f907e96e6a246b1d142bfb76df31ee"
        print("CHECKPOINT",repo,"SHA",model_sha,flush=True)
        tokenizer=EsmcTokenizer()
        model=EsmcForMaskedLM.from_pretrained(repo,revision=model_sha).eval().cpu()
    toks=tokenizer([seq],return_tensors="pt")
    ids=toks["input_ids"].squeeze(0).cpu()
    assert ids.shape[0]==len(seq)+2, f"Tokenization length mismatch: {ids.shape}"
    # Compare residue-token IDs to single-residue sequences to prove +1 indexing.
    aa_token={}
    for aa in sorted(set(seq+"ACDEFGHIKLMNPQRSTVWY")):
        trial=tokenizer([aa],return_tensors="pt")["input_ids"][0]
        assert len(trial)==3, (aa,trial.tolist())
        aa_token[aa]=int(trial[1])
    for j,aa in enumerate(seq):
        assert int(ids[j+1])==aa_token[aa], f"Noncanonical token mapping at {j+1}"
    mask_id=tokenizer.mask_token_id
    assert mask_id is not None, "No mask token id"
    ckpt=a.out_dir/"site_llr_partial.json"
    score_by_site={}
    if ckpt.exists():
        prev=json.loads(ckpt.read_text())
        assert prev["model"]==a.model and prev["model_sha"]==model_sha and prev["sequence_sha256"]==meta["sequence_sha256"]
        score_by_site={int(k):v for k,v in prev["site_scores"].items()}
    for n,pos in enumerate(positions,1):
        if pos in score_by_site: continue
        xi=ids.clone()
        xi[pos]=mask_id
        inputs={k:(xi.unsqueeze(0) if k=="input_ids" else v) for k,v in toks.items()}
        with torch.inference_mode():
            logit=model(**inputs).logits[0,pos].to(dtype=torch.float32).cpu()
        wt_logit=float(logit[aa_token[seq[pos-1]]])
        site_scores={aa:float(logit[tok_id]-wt_logit) for aa,tok_id in aa_token.items()}
        score_by_site[pos]=site_scores
        ckpt.write_text(json.dumps({"model":a.model,"model_sha":model_sha,"sequence_sha256":meta["sequence_sha256"],"site_scores":score_by_site},sort_keys=True)+"\n")
        print(f"position {pos} ({n}/{len(positions)}) completed elapsed {time.time()-started:.1f}s",flush=True)
    scored=a.out_dir/(a.model+"_zero_shot.csv")
    with scored.open("w",newline="") as fh:
        writer=csv.writer(fh)
        writer.writerow(["position","wildtype","mutant","score"])
        for pos,wt,mut in keys:
            writer.writerow([pos,wt,mut,format(score_by_site[pos][mut],".12g")])
    provenance={
      "model":a.model,"repo":repo,"revision":model_sha,
      "scoring":"masked-marginal logit(mutant)-logit(wildtype) at mutated site on exact unmutated JUN bZIP 62-aa construct",
      "aa_scope":"canonical_20_residues","residue_numbering":"one-based within experimental construct",
      "n_positions":len(positions),"n_mutation_keys":len(keys),
      "sequence_sha256":meta["sequence_sha256"],
      "predictions_sha256":sha256(scored),
      "training_data_from_this_benchmark":False,
      "assay_outcomes_seen_during_inference":False,
      "context_specific":False,
      "calibration_labels_used":0,
      "runtime_seconds":round(time.time()-started,2),
      "torch_version":torch.__version__,
      "device":"cpu",
    }
    (a.out_dir/(a.model+"_provenance.json")).write_text(json.dumps(provenance,indent=2)+"\n")
    print("COMPLETE",json.dumps(provenance),flush=True)
if __name__=="__main__":main()