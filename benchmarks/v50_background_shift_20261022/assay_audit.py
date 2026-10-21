"""Reproducible *coverage* and benign fluorescence generalization audit.

This is NOT a binder-design optimizer, not frozen V49, and not an inferred
20-mutation biological prediction. Its purpose is to establish which claims
the observed assay actually supports before model architecture exploration.
No datasets or protein sequences are bundled.
"""
from __future__ import annotations
import argparse
import collections
import csv
import hashlib
import json
import math
import re
from pathlib import Path

MUTATION = re.compile(r"^([A-Z])([1-9][0-9]*)([A-Z])$")
AA = set("ACDEFGHIKLMNPQRSTVWY")
MISSING = {"", "WT", "wt", "wildtype", "Wildtype", "nan", "NaN", "NA"}

def mutations(text: str) -> tuple[str, ...]:
    """Parse reference substitutions, rejecting malformed or duplicate positions."""
    text = str(text).strip()
    if text in MISSING:
        return ()
    out, seen = [], set()
    for unit in text.split(":"):
        unit = unit.strip()
        m = MUTATION.fullmatch(unit)
        if m is None or m.group(1) not in AA or m.group(3) not in AA:
            raise ValueError("unrecognized substitution: " + unit)
        pos = int(m.group(2))
        if pos in seen or m.group(1) == m.group(3):
            raise ValueError("duplicate position or identical substitution: " + unit)
        seen.add(pos)
        out.append(unit)
    return tuple(out)

def load(path: Path, gene_override: str | None = None) -> tuple[list[dict], dict]:
    """Read public 2022 mixed GFP or legacy 2016 avGFP fluorescence export.

    The former stores linear brightness and a gene column; the latter stores
    log10 brightness without an explicit gene column. No cross-assay scaling
    or per-family normalization is inferred by this read operation.
    """
    if not path.is_file():
        raise FileNotFoundError(path)
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    records, invalid, examples = [], 0, []
    with path.open(newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        fields = set(reader.fieldnames or [])
        if "aa_genotype_native" not in fields:
            raise ValueError("missing aa_genotype_native column")
        if not ({"replicates_mean_brightness", "log_brightness"} & fields):
            raise ValueError("missing brightness column")
        if "gene" not in fields and not gene_override:
            raise ValueError("gene name must be explicit if source has no gene column")
        for row in reader:
            try:
                m = mutations(row["aa_genotype_native"])
                if "log_brightness" in fields:
                    log_signal = float(row["log_brightness"])
                else:
                    signal = float(row["replicates_mean_brightness"])
                    if not math.isfinite(signal) or signal <= 0:
                        raise ValueError("signal not positive finite")
                    log_signal = math.log10(signal)
                if not math.isfinite(log_signal):
                    raise ValueError("non-finite log brightness")
                gene = str(row.get("gene") or gene_override or "").strip()
                if not gene:
                    raise ValueError("missing family")
            except (ValueError, TypeError) as e:
                invalid += 1
                if len(examples) < 5:
                    examples.append(str(e))
                continue
            records.append({"gene": gene, "muts": m, "n": len(m),
                            "log_signal": log_signal})
    if not records:
        raise ValueError("no usable measurements")
    return records, {"raw_sha256": digest, "valid_rows": len(records),
                     "rejected_rows": invalid, "rejection_examples": examples}
def ranks(x: list[float]) -> list[float]:
    order = sorted(range(len(x)), key=lambda i: x[i])
    result = [0.0] * len(x)
    k = 0
    while k < len(x):
        j = k + 1
        while j < len(x) and x[order[k]] == x[order[j]]:
            j += 1
        avg_rank = ((k + 1) + j) / 2
        for i in order[k:j]:
            result[i] = avg_rank
        k = j
    return result

def pearson(x: list[float], y: list[float]) -> float | None:
    if len(x) != len(y) or len(x) < 3:
        return None
    mx, my = sum(x) / len(x), sum(y) / len(y)
    dx, dy = [v-mx for v in x], [v-my for v in y]
    den = (sum(a*a for a in dx) * sum(b*b for b in dy))**0.5
    return sum(a*b for a,b in zip(dx,dy))/den if den > 0 else None

def spearman(x: list[float], y: list[float]) -> float | None:
    return pearson(ranks(x), ranks(y))

def evaluate_family(rows: list[dict], high_mutations: int = 20) -> dict:
    counts = collections.Counter(r["n"] for r in rows)
    wt = [r["log_signal"] for r in rows if r["n"] == 0]
    single: dict[str, list[float]] = collections.defaultdict(list)
    for r in rows:
        if r["n"] == 1:
            single[r["muts"][0]].append(r["log_signal"])
    result = {
        "measured_variants":len(rows),
        "mutation_count_histogram":{str(k):v for k,v in sorted(counts.items())},
        "maximum_measured_substitutions":max(counts),
        "measured_variants_at_or_above_target":sum(v for n,v in counts.items() if n >= high_mutations),
        "target_substitutions":high_mutations,
        "target_20_mutant_measurements_exist":sum(v for n,v in counts.items() if n >= high_mutations)>0,
        "target_20_mutant_claim_validated":False,
        "single_variant_count":counts.get(1,0),
        "wildtype_variant_count":counts.get(0,0),
        "evaluation_protocol":"train WT and single-substitution records only; score >=3 substitutions"
    }
    if not wt or not single:
        result["baseline"]="not run: wildtype or single-substitution reference missing"
        return result
    base=sum(wt)/len(wt)
    effects={key:sum(vals)/len(vals)-base for key,vals in single.items()}
    held=[r for r in rows if r["n"]>=3]
    # Fair score only the subset for which *all* component single substitutions
    # have measured single-mutant records. Unknown substitutions are not imputed.
    covered=[r for r in held if all(m in effects for m in r["muts"])]
    result["heldout_multimutant_count"]=len(held)
    result["fully_supported_heldout_count"]=len(covered)
    result["fully_supported_at_or_above_target"]=sum(r["n"]>=high_mutations for r in covered)
    result["fully_supported_fraction"]=len(covered)/len(held) if held else 0
    result["twenty_substitution_status"]="INSUFFICIENT FOR VALIDATION: no prospective independent 20-mutant holdout; retrospective counts are not a tested design claim"
    if len(covered)<3:
        result["baseline"]="not run: insufficient fully supported multi-mutants"
        return result
    obs=[r["log_signal"] for r in covered]
    additive=[base+sum(effects[m] for m in r["muts"]) for r in covered]
    burden=[-r["n"] for r in covered]
    result["measured_multimutant_baseline"]={
      "additive_single_effect_spearman":spearman(obs,additive),
      "mutation_burden_spearman":spearman(obs,burden),
      "additive_mean_absolute_log10_error":sum(abs(a-b) for a,b in zip(obs,additive))/len(obs),
      "n_fully_supported":len(covered),
      "extrapolation_warning":"This is a retrospective fluorescence assay, not protein interaction, de novo design, or validation at 20 substitutions."
    }
    result["by_mutation_count"]={}
    for label, lower, upper in [("3-5",3,5),("6-10",6,10),("11-15",11,15),("16-19",16,19),("20+",20,10000)]:
        indices=[i for i,r in enumerate(covered) if lower<=r["n"]<=upper]
        result["by_mutation_count"][label]={
            "n":len(indices),
            "spearman":spearman([obs[i] for i in indices],[additive[i] for i in indices])
        }
    return result

def audit(records: list[dict], provenance: dict, high_mutations: int = 20) -> dict:
    groups: dict[str, list[dict]] = collections.defaultdict(list)
    for rec in records:
        groups[rec["gene"]].append(rec)
    return {
      "scope":"observed benign GFP fluorescence, not binding or structural geometry",
      "protocol_version":"v50-audit-20261022",
      "data":provenance,
      "reference_alignment":"gene-native numbering only; NO cross-homolog mutation IDs mapped",
      "v49_applicability":"NOT ELIGIBLE: these are differing mutable protein backgrounds, with no matched partner-specific response matrix and no sparse unseen-partner calibration",
      "claims":{"actual_20_mutant_performance":False,"de_novo_binding_prediction":False,
                "internal_v49_improvement":False},
      "families":{k:evaluate_family(v,high_mutations) for k,v in sorted(groups.items())}
    }

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--gene",type=str,default=None,help="required if input lacks a gene column")
    p.add_argument("--target-substitutions",type=int,default=20)
    args=p.parse_args()
    if not 1<=args.target_substitutions<=1000:
        p.error("target-substitutions must be 1..1000")
    rows,prov=load(args.input,args.gene)
    result=audit(rows,prov,args.target_substitutions)
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    print(json.dumps({"valid":prov["valid_rows"],
      "rejected":prov["rejected_rows"],
      "families":{k:{"max":v["maximum_measured_substitutions"],
                     "20_plus":v["measured_variants_at_or_above_target"],
                     "20_plus_supported":v.get("fully_supported_at_or_above_target",0),
                     "supported_heldout":v.get("fully_supported_heldout_count",0),
                     "baseline":v.get("measured_multimutant_baseline",{}).get("additive_single_effect_spearman")}
                  for k,v in result["families"].items()}},indent=2))

if __name__=="__main__":
    main()
