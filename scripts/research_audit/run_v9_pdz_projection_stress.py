#!/usr/bin/env python3
from __future__ import annotations
import csv, hashlib, io, json, math, re
from collections import defaultdict, Counter
from pathlib import Path
import numpy as np

AA = "ACDEFGHIKLMNPQRSTVWY"
SOURCE_ROOT = Path("/tmp/cigat-pdz-audit-20261008")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/v9_pdz_nuisance_projection_stress_20261008"
COHORTS = {
    "psd95_pdz2": ("psd95_pdz2_cript", "psd95_pdz2_nmdar2a"),
    "nherf3_pdz1": ("nherf3_pdz1_dap-1", "nherf3_pdz1_uhmk1"),
}
MIN_ALTS = 15
SEED = 20261008
BOOT = 10000

def sha256_bytes(raw: bytes) -> str:
    return hashlib.sha256(raw).hexdigest()

def strip_native_stop(seq: str) -> str:
    return seq[:-1] if seq.endswith("*") else seq

def truth(v) -> bool:
    return str(v).strip().lower() in ("true","t","1")

def load_sources():
    pins_path = SOURCE_ROOT / "selected_source_pins.json"
    pins = json.loads(pins_path.read_text())
    tables, hashes = {}, {}
    for pin in pins["selected_members"]:
        path = pin["path"]
        if "/singles_fitness/" not in path:
            continue
        raw = (SOURCE_ROOT / "selected_sources" / path).read_bytes()
        digest = sha256_bytes(raw)
        if digest != pin["sha256"]:
            raise ValueError(f"source digest changed: {path}")
        lib = path.split("singles_original_background_")[1][:-4]
        tables[lib] = list(csv.DictReader(io.StringIO(raw.decode())))
        hashes[path] = digest
    return tables, hashes, sha256_bytes(pins_path.read_bytes())

def reference(rows):
    refs = {strip_native_stop(r["aa_seq"]) for r in rows if float(r["Nham_aa"]) == 0}
    if len(refs) != 1:
        raise ValueError("reference missing or ambiguous")
    return refs.pop()

def prepare(rows, wt):
    pat = re.compile(r"^([%s])([0-9]+)([%s])$" % (AA, AA))
    grouped = defaultdict(list)
    audit = Counter(total_rows=len(rows))
    for row in rows:
        if float(row["Nham_aa"]) != 1:
            audit["not_single_aa"] += 1
            continue
        seq = strip_native_stop(row["aa_seq"])
        if truth(row["indel"]) or truth(row["STOP"]) or len(seq) != len(wt) or any(x not in AA for x in seq):
            audit["invalid_sequence"] += 1
            continue
        m = pat.fullmatch(row["mut_id"])
        diffs = [(i+1,a,b) for i,(a,b) in enumerate(zip(wt,seq)) if a != b]
        if m is None or len(diffs) != 1:
            audit["identity_failure"] += 1
            continue
        pos, old, new = diffs[0]
        if (old,pos,new) != (m[1], int(m[2]), m[3]):
            audit["annotation_failure"] += 1
            continue
        try:
            value = float(row["fitness_norm"])
        except (ValueError, TypeError):
            audit["nonfinite"] += 1
            continue
        if not math.isfinite(value):
            audit["nonfinite"] += 1
            continue
        key = (int(row["block"]), row["mut_id"], seq)
        grouped[key].append({"value":value, "position":pos, "wt":old, "mut":new})
    audit["ambiguous_keys"] = sum(len(v)>1 for v in grouped.values())
    kept = {k:v[0] for k,v in grouped.items() if len(v)==1}
    audit["kept"] = len(kept)
    return kept, dict(audit)

def ranks(x):
    x=np.asarray(x)
    order=np.argsort(x, kind="mergesort")
    out=np.empty(len(x),dtype=float)
    i=0
    while i<len(x):
        j=i+1
        while j<len(x) and x[order[j]]==x[order[i]]:
            j+=1
        out[order[i:j]]=(i+j-1)/2.0+1.0
        i=j
    return out

def pearson(x,y):
    x=np.asarray(x,dtype=float); y=np.asarray(y,dtype=float)
    x=x-x.mean(); y=y-y.mean()
    den=float(np.linalg.norm(x)*np.linalg.norm(y))
    return None if den <= 1e-15 else float(np.dot(x,y)/den)

def spearman(x,y):
    return pearson(ranks(x),ranks(y))

def top3_jaccard(x,y, labels):
    k=min(3,len(x))
    ix=np.argsort(np.asarray(x))[-k:]
    iy=np.argsort(np.asarray(y))[-k:]
    a={labels[i] for i in ix}; b={labels[i] for i in iy}
    return float(len(a&b)/len(a|b)) if a|b else None

def summarize(vals):
    a=np.asarray(vals,dtype=float)
    return {
        "n": int(len(a)),
        "mean": float(np.mean(a)) if len(a) else None,
        "median": float(np.median(a)) if len(a) else None,
        "q25": float(np.quantile(a,.25)) if len(a) else None,
        "q75": float(np.quantile(a,.75)) if len(a) else None,
        "min": float(np.min(a)) if len(a) else None,
        "max": float(np.max(a)) if len(a) else None,
    }

def bootstrap_mean(vals, rng):
    a=np.asarray(vals,dtype=float)
    if len(a)<2:
        return None
    means=np.empty(BOOT,dtype=float)
    for i in range(BOOT):
        idx=rng.integers(0,len(a),size=len(a))
        means[i]=float(np.mean(a[idx]))
    return [float(x) for x in np.quantile(means,[.025,.975])]

def main():
    tables, hashes, pins_sha = load_sources()
    positions=[]
    source_audits={}
    eligible_raw=0
    degenerate=0
    for domain, targets in COHORTS.items():
        wt=reference(tables[domain])
        if any(reference(tables[t]) != wt for t in targets):
            raise ValueError("reference mismatch across contexts")
        preps={}
        for lib in (domain,)+targets:
            preps[lib], source_audits[lib] = prepare(tables[lib], wt)
        quality, first, second = (preps[domain], preps[targets[0]], preps[targets[1]])
        keys=sorted(set(quality)&set(first)&set(second))
        grouped=defaultdict(list)
        for k in keys:
            block, mut_id, seq = k
            rec=quality[k]
            grouped[(domain,block,rec["position"],rec["wt"])].append(
                (rec["mut"], quality[k]["value"], first[k]["value"]-second[k]["value"])
            )
        for (dom,block,pos,wt_aa), rows in sorted(grouped.items()):
            by_mut=defaultdict(list)
            for mut,q,d in rows:
                by_mut[mut].append((q,d))
            unique=[(mut,vals[0][0],vals[0][1]) for mut,vals in sorted(by_mut.items()) if len(vals)==1]
            if len(unique)<MIN_ALTS:
                continue
            eligible_raw += 1
            muts=[x[0] for x in unique]
            q=np.asarray([x[1] for x in unique],dtype=float)
            d=np.asarray([x[2] for x in unique],dtype=float)
            q0=q-q.mean(); d0=d-d.mean()
            q2=float(np.dot(q0,q0)); d2=float(np.dot(d0,d0))
            if q2<=1e-15 or d2<=1e-15:
                degenerate += 1
                continue
            dot=float(np.dot(q0,d0))
            c2=float((dot*dot)/(q2*d2))
            alpha=dot/q2
            residual=d0-alpha*q0
            retained=float(np.dot(residual,residual)/d2)
            corr=pearson(d,q)
            rank=spearman(d0,residual)
            top_orig=muts[int(np.argmax(d0))]
            top_res=muts[int(np.argmax(residual))]
            positions.append({
                "domain":dom, "block":int(block), "position":int(pos), "wt":wt_aa,
                "alternatives":len(unique),
                "pearson_target_contrast_vs_abundance":corr,
                "squared_cosine_overlap":c2,
                "retained_contrast_energy_fraction":retained,
                "rank_spearman_original_vs_projected":rank,
                "top1_preserved": bool(top_orig==top_res),
                "top3_jaccard": top3_jaccard(d0,residual,muts),
            })
    rng=np.random.default_rng(SEED)
    retained=[p["retained_contrast_energy_fraction"] for p in positions]
    ranks_all=[p["rank_spearman_original_vs_projected"] for p in positions if p["rank_spearman_original_vs_projected"] is not None]
    c2s=[p["squared_cosine_overlap"] for p in positions]
    top1=[1.0 if p["top1_preserved"] else 0.0 for p in positions]
    top3=[p["top3_jaccard"] for p in positions if p["top3_jaccard"] is not None]
    material=sum(x>=.25 for x in c2s)
    strata={}
    for key in sorted({(p["domain"],p["block"]) for p in positions}):
        ps=[p for p in positions if (p["domain"],p["block"])==key]
        strata[f"{key[0]}:block{key[1]}"]={
            "positions":len(ps),
            "retained":summarize([p["retained_contrast_energy_fraction"] for p in ps]),
            "squared_cosine_overlap":summarize([p["squared_cosine_overlap"] for p in ps]),
            "rank_spearman":summarize([p["rank_spearman_original_vs_projected"] for p in ps if p["rank_spearman_original_vs_projected"] is not None]),
            "top1_preservation_fraction":float(np.mean([p["top1_preserved"] for p in ps])) if ps else None,
        }
    underpowered=len(positions)<20
    material_risk=(not underpowered) and (material/len(positions)>=.25)
    median_nonbenign=(not underpowered) and (float(np.median(retained))<.80)
    top1_nonbenign=(not underpowered) and (float(np.mean(top1))<.70)
    if underpowered:
        verdict="UNDERPOWERED_NO_ARCHITECTURE_SELECTION"
    elif material_risk or median_nonbenign or top1_nonbenign:
        verdict="MATERIAL_SIGNAL_ERASURE_RISK"
    else:
        verdict="NO_MATERIAL_RISK_DETECTED_IN_THIS_STRESS_TEST"
    report={
        "schema_version":1,
        "status":verdict,
        "novelty_claim":"NONE",
        "architecture_training_authorized":False,
        "original_final_holdout_used":False,
        "source":{"record_id":15978782,"source_code_commit":"657054dda770465c108869e2b68e7035713c14b4",
                  "selected_source_pins_sha256":pins_sha,"input_sha256":hashes},
        "freeze":{"min_alternatives":MIN_ALTS,"bootstrap_seed":SEED,"bootstrap_repeats":BOOT,
                  "underpowered_below_positions":20,"material_overlap_threshold_c2":.25,
                  "material_overlap_fraction_threshold":.25,"median_retained_benign_threshold":.80,
                  "top1_preservation_benign_threshold":.70},
        "counts":{"eligible_positions_before_degeneracy":eligible_raw,
                  "degenerate_positions":degenerate,"nondegenerate_positions":len(positions),
                  "positions_c2_ge_0_25":material,
                  "fraction_positions_c2_ge_0_25":float(material/len(positions)) if positions else None},
        "pooled_equal_position":{
            "retained_contrast_energy_fraction":summarize(retained),
            "retained_mean_bootstrap_ci95":bootstrap_mean(retained,rng) if retained else None,
            "squared_cosine_overlap":summarize(c2s),
            "rank_spearman_original_vs_projected":summarize(ranks_all),
            "rank_mean_bootstrap_ci95":bootstrap_mean(ranks_all,rng) if ranks_all else None,
            "top1_preservation_fraction":float(np.mean(top1)) if top1 else None,
            "top3_jaccard":summarize(top3),
        },
        "strata":strata,
        "decision_flags":{"underpowered":underpowered,"material_overlap_risk":material_risk,
                          "median_retained_nonbenign":median_nonbenign,
                          "top1_preservation_nonbenign":top1_nonbenign},
        "interpretation_scope":[
            "Direct measured original-background PDZ phenotypes only.",
            "Uniform observed-alternative Euclidean geometry; not a ProteinMPNN Fisher metric.",
            "One coarse PDZ family; no family-generalization evidence.",
            "Projection residual decorrelation is algebraic and is not itself evidence of biological disentanglement."
        ],
        "positions":positions,
        "source_audits":source_audits,
    }
    OUT.mkdir(parents=True,exist_ok=True)
    text=json.dumps(report,indent=2,sort_keys=True)+"\n"
    (OUT/"projection_stress.json").write_text(text)
    digest=hashlib.sha256(text.encode()).hexdigest()
    summary={k:report[k] for k in ["status","counts","pooled_equal_position","decision_flags","strata"]}
    summary["result_sha256"]=digest
    (OUT/"summary.json").write_text(json.dumps(summary,indent=2,sort_keys=True)+"\n")
    print(json.dumps(summary,indent=2,sort_keys=True))

if __name__=="__main__":
    main()
