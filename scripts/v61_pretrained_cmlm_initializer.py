"""Cache ORIGINAL ByProt pretrained ProteinMPNN-CMLM decoder initialization.

The unmodified original CMLM decoder is loaded from Zenodo checkpoint with
STRICT weights; target tokens visible and the ENTIRE binder unknown.
The resulting binder sequence is a structure-conditioned initial guess for
LM-Design-style ESM-2 repeated full-sequence denoising, no ground-truth binder
tokens at initialization.
"""
from __future__ import annotations
import argparse,hashlib,importlib.util,sys,json,torch,time
from pathlib import Path
from v60_official_encoder_probe import load_official_encoder,upstream_encoder_class,CHECKPOINT

SOURCE=Path("/mnt/d/LMDesign_Official_Reference_20261023/src/byprot/models/fixedbb/protein_mpnn_cmlm")
# Based on actual original Alphabet('protein_mpnn'): 2-21 corresponding to
# ARNDCQEGHILKMFPSTWYV. 0 pad; 1 mask/unk.
ALPHABET="ARNDCQEGHILKMFPSTWYV"


def decoder_class():
    upstream_encoder_class()
    spec=importlib.util.spec_from_file_location("v60_official_byprot.decoder",SOURCE/"decoder.py")
    mod=importlib.util.module_from_spec(spec)
    sys.modules[spec.name]=mod
    spec.loader.exec_module(mod)
    return mod.MPNNSequenceDecoder


def pretrained_models():
    encoder=load_official_encoder()
    Decoder=decoder_class()
    model=Decoder(n_vocab=22,d_model=128,n_layers=3,dropout=0.,
                  random_decoding_order=True,nar=True,crf=False)
    ckpt=torch.load(CHECKPOINT,map_location="cpu",weights_only=False)
    weights={k.removeprefix("model.decoder."):v for k,v in ckpt["state_dict"].items()
             if k.startswith("model.decoder.")}
    loaded=model.load_state_dict(weights,strict=True)
    return encoder,model.requires_grad_(False).eval()


def cmlm_init(encoder,decoder,coords_t,coords_b,seq_t):
    nt,nb=coords_t.shape[0],coords_b.shape[0]
    x=torch.cat((coords_t,coords_b))[None]
    mask=torch.ones((1,nt+nb))
    ids=torch.cat((torch.arange(nt),torch.arange(nb)+nt+100))[None]
    groups=torch.cat((torch.ones(nt),torch.full((nb,),2)))[None]
    prev=torch.ones((1,nt+nb),dtype=torch.long)
    prev[0,:nt]=torch.tensor([ALPHABET.index(a)+2 for a in seq_t],dtype=torch.long)
    with torch.inference_mode():
        memory=encoder(x,mask,residue_idx=ids,chain_idx=groups)
        logits,feats=decoder(prev_tokens=prev,memory=memory,
                             memory_mask=mask)
    if logits.shape!=(1,nt+nb,22):
        raise ValueError(f"Unexpected original CMLM decoder output: {logits.shape}")
    # From the original 20 canonical AA output slots; prohibit special tokens.
    scores=logits[0,nt:,2:22]
    first=scores.argmax(-1)
    return "".join(ALPHABET[int(i)] for i in first),{
        "nll_no_binder_input":True,
        "mean_top20_confidence":float(scores.softmax(-1).max(-1).values.mean()),
    },scores.detach().clone()


def run(args):
    torch.set_num_threads(2)
    t=time.monotonic()
    data=torch.load(args.fouratom_cache,map_location="cpu",weights_only=False)
    esm=torch.load(args.esm_cache,map_location="cpu",weights_only=False)
    if data["source_manifest_sha256"]!=esm["manifest_sha256"]:
        raise ValueError("Source dataset mismatch")
    manifest=json.loads(args.manifest.read_text())
    if manifest["sha256"]!=esm["manifest_sha256"]:raise ValueError("Wrong source manifest")
    target_sequences={r["example_id"]:r["target"]["sequence"] for r in manifest["payload"]["records"] if r["split"] in ("train","val") }
    enc,dec=pretrained_models()
    results={
        "source_manifest_sha256":esm["manifest_sha256"],
        "official_pretrained_encoder_and_decoder_strict":True,
        "original_checkpoint_sha256":hashlib.sha256(CHECKPOINT.read_bytes()).hexdigest(),
        "target_sequence_visible":True,
        "binder_sequence_all_unknown_on_initialization":True,
        "model_version":"Official original CMLM checkpoint, separately from scaled 8M ESM adapter",
        "split":{"train":{},"val":{}}
    }
    for split in ("train","val"):
        for index,ex in enumerate(esm[split],1):
            s=data["split"][split][ex["example_id"]]
            seq_t=target_sequences[ex["example_id"]]
            if len(seq_t)!=s["target_coords"].shape[0]:
                raise ValueError("Visible target length mismatch")
            init,details,scores=cmlm_init(enc,dec,s["target_coords"],s["binder_coords"],seq_t)
            if len(init)!=ex["labels"].numel():
                raise ValueError("Original CMLM binder output length mismatch")
            results["split"][split][ex["example_id"]]={"sequence":init,"stats":details,"logits_20":scores}
            if index%60==0:
                print(json.dumps({"phase":"official_CMLM_initialization","split":split,
                    "done":index,"total":len(esm[split]),
                    "elapsed":round(time.monotonic()-t,2)}),flush=True)
    args.out.parent.mkdir(parents=True,exist_ok=True)
    torch.save(results,args.out)
    print(json.dumps({"stage":"CMLM_INITIALIZATION_CACHED",
                      "train":len(results["split"]["train"]),
                      "dev":len(results["split"]["val"]),
                      "seconds":time.monotonic()-t}),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--fouratom-cache",type=Path,required=True)
    p.add_argument("--esm-cache",type=Path,required=True)
    p.add_argument("--manifest",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    run(p.parse_args())
