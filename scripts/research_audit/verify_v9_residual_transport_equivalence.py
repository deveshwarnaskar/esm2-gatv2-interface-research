#!/usr/bin/env python3
from __future__ import annotations
import hashlib, json
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/v9_transport_partial_id_audit_20261008"
AA = list("ACDEFGHIKLMNPQRSTVWY")
SEEDS = [7,17,27,20261008]

def softmax(x):
    x=np.asarray(x,dtype=float); x=x-np.max(x); e=np.exp(x); return e/e.sum()

def kl(p,q):
    p=np.asarray(p);q=np.asarray(q);return float(np.sum(p*np.log(p/q)))

def objective(p,u,p0,tau):
    return float(np.dot(p,u)-tau*kl(p,p0))

def main():
    checks=[]
    max_reconstruct=0.0
    max_gauge=0.0
    min_closed_form_margin=float("inf")
    sign_scale=[]
    for seed in SEEDS:
        rng=np.random.default_rng(seed)
        p0=rng.dirichlet(np.ones(20)*1.7)
        u=rng.normal(0,1,size=20)
        tau=float(rng.uniform(.3,2.0))
        p=softmax(np.log(p0)+u/tau)
        # Any strictly positive categorical output can be represented as P0 + additive residual.
        target=rng.dirichlet(np.ones(20)*1.3)
        residual=np.log(target)-np.log(p0)
        rebuilt=softmax(np.log(p0)+residual)
        err=float(np.max(np.abs(rebuilt-target)))
        max_reconstruct=max(max_reconstruct,err)
        # Softmax gauge invariance.
        c=float(rng.normal())
        gauged=softmax(np.log(p0)+(residual+c))
        gauge_err=float(np.max(np.abs(gauged-target)))
        max_gauge=max(max_gauge,gauge_err)
        # Closed-form exponential tilt should beat nearby random simplex perturbations for the KL-regularized objective.
        base=objective(p,u,p0,tau)
        margins=[]
        for _ in range(10000):
            eps=float(rng.uniform(0,0.25))
            r=rng.dirichlet(np.ones(20))
            q=(1-eps)*p+eps*r
            margins.append(base-objective(q,u,p0,tau))
        margin=float(min(margins))
        min_closed_form_margin=min(min_closed_form_margin,margin)
        checks.append({"seed":seed,"tau":tau,"arbitrary_target_reconstruction_max_abs_error":err,
                       "softmax_gauge_max_abs_error":gauge_err,"minimum_objective_margin_vs_10000_nearby_points":margin})
        # Same ordinal utility direction, different positive scales: same ranking, very different probabilities.
        direction=rng.normal(size=20)
        order=np.argsort(direction).tolist()
        rows=[]
        for scale in [0.1,0.3,1.0,3.0,10.0]:
            ps=softmax(np.log(p0)+scale*direction)
            rows.append({"scale":scale,"argmax":AA[int(np.argmax(direction))],"probability_argmax":float(ps[np.argmax(direction)]),
                         "entropy":float(-np.sum(ps*np.log(ps))),"distribution":ps.tolist()})
        tv=[]
        for i in range(len(rows)-1):
            a=np.asarray(rows[i]["distribution"]);b=np.asarray(rows[i+1]["distribution"])
            tv.append(float(.5*np.sum(np.abs(a-b))))
        sign_scale.append({"seed":seed,"utility_order":order,"scales":rows,"adjacent_scale_total_variation":tv})
    report={
      "schema_version":1,
      "novelty_claim":"NONE",
      "mathematical_results":{
        "max_arbitrary_target_reconstruction_error":max_reconstruct,
        "max_softmax_gauge_error":max_gauge,
        "minimum_closed_form_objective_margin_vs_sampled_nearby_points":min_closed_form_margin,
        "p0_residual_representation":"For any P0(a)>0 and target p(a)>0, u(a)=log p(a)-log P0(a) gives softmax(log P0+u)=p exactly up to floating point.",
        "kl_variational_form":"For tau>0, argmax_p <p,u> - tau KL(p||P0) is p(a) proportional to P0(a) exp(u(a)/tau).",
        "ordinal_underidentification":"Positive rescaling of one utility direction preserves its amino-acid ordering while changing the categorical probability distribution and entropy. Sign/rank supervision alone therefore does not calibrate probability scale."
      },
      "checks":checks,
      "ordinal_scale_examples":sign_scale,
      "interpretation":[
        "A transport/trust-region layer that outputs an interior categorical distribution is still representable by the original additive-residual parameterization; its novelty would have to come from a nontrivial constraint/inductive bias, not a new output class.",
        "KL-regularized guidance is exactly an exponential tilt of the prior and is algebraically the same family as scaled additive logits.",
        "Set-valued or partially identified outputs can honestly represent ordinal uncertainty, but ordinal labels alone do not identify a unique normalized 20-AA probability distribution."
      ]
    }
    OUT.mkdir(parents=True,exist_ok=True)
    raw=json.dumps(report,indent=2,sort_keys=True)+"\n"
    (OUT/"equivalence.json").write_text(raw)
    digest=hashlib.sha256(raw.encode()).hexdigest()
    summary={"result_sha256":digest,"max_reconstruction_error":max_reconstruct,"max_gauge_error":max_gauge,
             "minimum_sampled_objective_margin":min_closed_form_margin,"seeds":SEEDS}
    (OUT/"summary.json").write_text(json.dumps(summary,indent=2,sort_keys=True)+"\n")
    print(json.dumps(summary,indent=2,sort_keys=True))

if __name__=="__main__": main()
