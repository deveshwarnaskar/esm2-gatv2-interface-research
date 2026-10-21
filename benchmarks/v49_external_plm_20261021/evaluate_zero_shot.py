#!/usr/bin/env python3
"""Evaluate pretrained zero-shot sequence scores against frozen JUN outcomes.
No model training, tuning, calibration or protected holdout access.
Uses exact frozen eval masks/positions from replay, never reruns V49 gating.
"""
import argparse,csv,json,hashlib,sys
from pathlib import Path
import numpy as np
from compare_v49_jun import public_loader,DATA_SHA,PARTNER_SHA,hash_file,external_scores,bootstrap_diff
def main():
 p=argparse.ArgumentParser()
 p.add_argument("--repo",type=Path,required=True)
 p.add_argument("--workbook",type=Path,required=True)
 p.add_argument("--replay",type=Path,required=True)
 p.add_argument("--scores",type=Path,required=True)
 p.add_argument("--provenance",type=Path,required=True)
 p.add_argument("--out",type=Path,required=True)
 a=p.parse_args()
 repo=a.repo.resolve()
 assert hash_file(a.workbook)==DATA_SHA
 assert hash_file(repo/"audit_sources/v49/jun_partners.tsv")==PARTNER_SHA
 original=json.loads(a.replay.read_text())
 assert original["gate_permutations"]==5000 and original["scientific_mode"]=="FROZEN"
 pmeta=json.loads(a.provenance.read_text())
 assert pmeta["predictions_sha256"]==hash_file(a.scores)
 assert pmeta["calibration_labels_used"]==0 and not pmeta["assay_outcomes_seen_during_inference"]
 seqs,wt,targets,keys,y,nall=public_loader(repo)(a.workbook,repo/"audit_sources/v49/jun_partners.tsv")
 expected_set=set(targets)
 assert len(targets)==52 and len(keys)==294 and y.shape==(294,52)
 sys.path.insert(0,str(repo/"src"))
 from v49_ra_sact_reference import spearman
 z=external_scores(a.scores,keys)
 scores={}
 for fold in range(6):
  f=original["folds"][str(fold)]
  anchors=set(f["anchors"]);evaluation=np.array([j for j in range(len(keys)) if j not in anchors])
  assert len(evaluation)==282
  for t in f["heldout_contexts"]:
   i=targets.index(t)
   scores[t]=float(spearman(y[evaluation,i],z[evaluation]))
 assert set(scores)==expected_set
 zper=np.asarray([scores[t] for t in targets])
 ra=np.asarray([original["scores"]["RA_SACT"]["per_context"][t] for t in targets])
 result={
  "model":pmeta["model"],
  "revision":pmeta["revision"],
  "comparison_type":"EXTERNAL_ZERO_SHOT_SEQUENCE_ONLY_VS_EXPERIMENTALLY_CALIBRATED_V49",
  "warning":"Not same data budget: zero-shot LM sees no experimental calibration or partner specificity while V49 uses 12 target measurements and source landscapes. This comparison is diagnostic, not superiority proof.",
  "n_contexts":52,"n_mutations":294,"n_per_target_eval":282,
  "model_macro_spearman":float(zper.mean()),
  "v49_macro_spearman":float(ra.mean()),
  "v49_minus_model":bootstrap_diff(ra,zper),
  "model_per_context":dict(zip(targets,map(float,zper))),
  "source_provenance":str(a.provenance),
  "source_hash":hash_file(a.scores),
  "protected_final_holdout_opened":False
 }
 a.out.parent.mkdir(parents=True,exist_ok=True)
 a.out.write_text(json.dumps(result,indent=2)+"\n")
 print(json.dumps({k:result[k] for k in ("model","model_macro_spearman","v49_macro_spearman","v49_minus_model")},indent=2))
if __name__=="__main__":main()
