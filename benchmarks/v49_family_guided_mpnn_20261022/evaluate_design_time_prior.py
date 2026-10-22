#!/usr/bin/env python3
"""V49 family-conditioned ProteinMPNN *design-time* prior, real 3D scaffolds.

We verify V49 source-only prediction and exact 1-based JUN mutation -> PDB
residue -> official ProteinMPNN 21-amino-acid decoder mapping. We write an
official ProteinMPNN bias_by_res_jsonl, so the V49 family prior changes
sequence generation BEFORE amino acids are chosen, not after design.

Retrospective validation: 282 hidden JUN single-mutant response scores for
three known bound bZIP structures. Tests several predeclared prior strengths
and all baselines, not winner selection. NO de novo multi-mutation experimental
validation and NO claim docking or affinity improvement.
"""
from __future__ import annotations
import argparse, csv, hashlib, json, math, sys
from pathlib import Path
import numpy as np
from Bio.Align import PairwiseAligner
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
from scripts.experiments.run_v19_reference_kernel_jun_confirmation import (
    DATA_SHA,PARTNER_SHA,sha,load_jun_panels)
import v49_ra_sact_reference as v49

AA="ACDEFGHIKLMNPQRSTVWY"
MPNN_AA=AA+"X"
ALPHAS=(0.0,0.25,0.5,1.0,2.0)
CONFIGS={
    "FOS":("1fos.pdb","F","official_mpnn_baseline_fos"),
    "JUN":("1jun.pdb","B","official_mpnn_baseline_1jun"),
    "ATF2":("1t2k.pdb","C","official_mpnn_baseline_1t2k"),
}


def validate_pdb_sequence(reference:str,pdb_file:Path,chain_id:str,mutations):
    struct=PDBParser(QUIET=True).get_structure("design",str(pdb_file))
    residues=[r for r in struct[0][chain_id]
              if r.id[0]==" " and "CA" in r]
    seq="".join(seq1(r.resname) for r in residues)
    a=PairwiseAligner(mode="local",match_score=3,mismatch_score=-2,
                      open_gap_score=-9,extend_gap_score=-1)
    align=a.align(reference,seq)[0]
    indices={int(i):int(j) for i,j in zip(*align.indices) if i>=0 and j>=0}
    need={int(p)-1 for p,wt,mt in mutations}
    assert need.issubset(indices), "Refusing partial mutant-to-structure mapping"
    for p,wt,mt in mutations:
        i=int(p)-1
        assert reference[i]==wt and seq[indices[i]]==wt,(
            "Refusing identity-mismatched mutation",p,wt,seq[indices[i]])
    return seq,indices,{"pdb_chain":chain_id,"n_resolved":len(seq),
                        "n_assayed_positions":len(need),
                        "n_assayed_positions_aligned":len(need & set(indices)),
                        "reference_1based_to_pdb_1based":{str(i+1):j+1
                              for i,j in indices.items() if i in need}}


def load_mpnn_scores(mpnn_dir,model_npz,expected_chain):
    """MPNN predictor returns all chains concatenated, not just designed chain."""
    data=np.load(model_npz)
    assert {"log_p","S","design_mask"}.issubset(data.files)
    log_p=np.asarray(data["log_p"],dtype=float)
    sequence=np.asarray(data["S"],dtype=int)
    design=np.asarray(data["design_mask"],dtype=float)
    assert log_p.shape==(1,len(sequence),21)
    assert len(sequence)==len(design)
    indices=np.flatnonzero(design>0.5)
    assert len(indices)==len(expected_chain),(
        "MPNN design mask length mismatches structural chain",len(indices),len(expected_chain))
    observed="".join(MPNN_AA[k] for k in sequence[indices])
    assert observed==expected_chain,("MPNN output was reordered or misaligned",observed,expected_chain)
    return log_p[0,indices],{"design_mask_count":len(indices),
                             "number_of_mpnn_output_positions":len(sequence),
                             "chain_decoded_exactly":True,
                             "mpnn_output_file":model_npz.name}


def rankdata(x):
    from scipy.stats import rankdata
    return rankdata(np.asarray(x,dtype=float),method="average")


def spearman(pred,truth):
    a=rankdata(pred);b=rankdata(truth)
    return float(np.corrcoef(a,b)[0,1])


def metrics(scores,truth,e):
    x=scores[e];y=truth[e]
    assert len(x)==len(y)==282
    return {"spearman":spearman(x,y),
            "top_5_precision":float(len(set(np.argsort(-x)[:5])&
                          set(np.argsort(-y)[:5]))/5),
            "top_10_precision":float(len(set(np.argsort(-x)[:10])&
                          set(np.argsort(-y)[:10]))/10),
            "top_20_precision":float(len(set(np.argsort(-x)[:20])&
                          set(np.argsort(-y)[:20]))/20)}


def from_mpnn_v49_to_bias(ref,mpnn_seq,alignment,keys,latent,alpha):
    """Return official ProteinMPNN residue-position bias matrix [L,21].

    Standardization applies over all 294 PRE-EVALUATION V49 predictions;
    the held-out biological response outcomes never enter the bias.
    Unsupported alternatives and scaffold residues have exactly zero bias.
    All biases clipped to +/-2 in native sampling-logit space.
    """
    bias=np.zeros((len(mpnn_seq),21),dtype=float)
    seen=set()
    center=float(np.mean(latent))
    scale=max(float(np.std(latent)),1e-8)
    for (position,wt,aa),value in zip(keys,latent):
        ref_i=int(position)-1
        site=alignment[ref_i]
        key=(site,AA.index(aa))
        assert key not in seen and mpnn_seq[site]==wt
        seen.add(key)
        bias[key]=float(np.clip(alpha*((value-center)/scale),-2.0,2.0))
    assert len(seen)==294
    return bias


def run(args):
    root=args.repo.resolve()
    folder=Path(__file__).resolve().parent
    assert sha(args.workbook)==DATA_SHA
    assert sha(root/"audit_sources/v49/jun_partners.tsv")==PARTNER_SHA
    seqs,ref,targets,keys,resp,nall=load_jun_panels(
        args.workbook,root/"audit_sources/v49/jun_partners.tsv")
    Y=resp.T.astype(float)
    assert Y.shape==(52,294)
    scorecard={"status":"FAMILY_GUIDED_PROTEINMPNN_DESIGN_TIME_PRIOR_BENCHMARK",
       "comparison_scope":"REAL 3D PDB + genuine official ProteinMPNN backbone-only probabilities + frozen source-only V49; 282 heldout experimental SINGLE MUTATION responses/context, not measured newly designed proteins",
       "alpha_strengths_predeclared":ALPHAS,
       "physical_validation_status":"NOT RUN: no AF3/Boltz complex refold or experimental binding",
       "frozen_holdout_untouched":True,
       "frozen_v49_reference_unchanged":True,
       "source_workbook_sha256":sha(args.workbook),
       "structures":{}}
    for partner,(pdb,chain,subdir) in CONFIGS.items():
        t=targets.index(partner)
        fold=t%6
        src=[i for i in range(52) if i%6!=fold]
        policy=v49.fit_source_policy(Y[src],[seqs[targets[i]] for i in src],
                                     gate_seed=20261010+fold,gate_permutations=5000)
        anchors=np.asarray(policy.anchors,dtype=int)
        ev=np.asarray(policy.eval_indices,dtype=int)
        assert len(anchors)==12 and len(ev)==282
        latent=np.asarray(v49.predict_unseen_target(policy,Y[src],
                          seqs[partner],Y[t,anchors]),dtype=float)
        expected_seq,mapping,structure_audit=validate_pdb_sequence(
                    ref,folder.parent/"jun_fos_realpose_internal_20261022"/pdb,chain,keys)
        filename=folder/subdir/"unconditional_probs_only"/Path(pdb).stem
        mpnn,mpnn_audit=load_mpnn_scores(args.mpnn_dir,filename.with_suffix(".npz"),expected_seq)
        v49_scores=np.asarray(latent)
        mpnn_scores=[]
        for pos,wt,aa in keys:
            k=mapping[int(pos)-1]
            i=AA.index(aa);j=AA.index(wt)
            mpnn_scores.append(float(mpnn[k,i]-mpnn[k,j]))
        mpnn_scores=np.asarray(mpnn_scores,dtype=float)
        # Standardization is available at inference using model scores only.
        mpnn_z=(mpnn_scores-mpnn_scores.mean())/max(float(mpnn_scores.std()),1e-8)
        v49_z=(v49_scores-v49_scores.mean())/max(float(v49_scores.std()),1e-8)
        evaluations={
            "MPNN_ONLY":metrics(mpnn_z,Y[t],ev),
            "V49_ONLY":metrics(v49_z,Y[t],ev)
        }
        for alpha in ALPHAS:
            name=f"MPNN_PLUS_V49_ALPHA_{alpha:g}"
            evaluations[name]=metrics(mpnn_z+alpha*v49_z,Y[t],ev)
        # Write actual official bias_by_res JSONL mapping for *sequence generation*.
        # all MPNN parsed model chains must receive length-matching arrays.
        sys.path.insert(0,str(args.mpnn_dir))
        from protein_mpnn_utils import parse_PDB
        parsed=parse_PDB(str(folder.parent/"jun_fos_realpose_internal_20261022"/pdb))[0]
        model_name=str(parsed["name"])
        chains={k.split("seq_chain_")[-1]:str(v) for k,v in parsed.items()
                if k.startswith("seq_chain_")}
        assert chains[chain]==expected_seq
        bias=from_mpnn_v49_to_bias(ref,expected_seq,mapping,keys,latent,args.generate_alpha)
        per_res={}
        for c,sequence in chains.items():
            per_res[c]=(bias if c==chain else np.zeros((len(sequence),21))).tolist()
        outbias=folder/(f"{partner.lower()}_v49_bias_alpha_{args.generate_alpha:g}.jsonl")
        outbias.write_text(json.dumps({model_name:per_res})+"\n")
        scorecard["structures"][partner]={
            "pdb":pdb,"binder_chain":chain,
            "parent_PDB_construct_is_exact_assay":False,
            "mapping":structure_audit,"mpnn":mpnn_audit,
            "frozen_12_anchors":list(map(int,anchors)),
            "evaluated_mutation_count":len(ev),
            "n_support_mutant_identities":len(keys),
            "v49_source_context_count":len(src),
            "baseline_and_predeclared_fusions":evaluations,
            "bias_file":outbias.name,
            "bias_nonzero_entries":int(np.count_nonzero(bias)),
            "bias_abs_max":float(np.abs(bias).max()),
            "native_MPNN_sampling_bias_format_verified":True}
        print(partner,json.dumps({k:v["spearman"] for k,v in evaluations.items()}),flush=True)
    args.out.write_text(json.dumps(scorecard,indent=2,sort_keys=True)+"\n")
    print("wrote",args.out,flush=True)


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--repo",type=Path,required=True)
    ap.add_argument("--workbook",type=Path,required=True)
    ap.add_argument("--mpnn-dir",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--generate-alpha",type=float,default=1.0)
    run(ap.parse_args())