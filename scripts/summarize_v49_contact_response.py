"""Summarize ALL fixed contexts/seeds; do not infer independent significance from n=3."""
import json
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parents[1];out=root/'results/v49_contact_response_20261022'
r=json.loads((out/'results.json').read_text());assert r['status']=='COMPLETE'
assert len(r['contexts'])==3 and all(len(c['runs'])==9 for c in r['contexts'].values())
metrics=['spearman','mae','precision_at_5','precision_at_10']
s=dict(status='COMPLETE',task='measured known-reference mutation-response prediction',
 original_final_holdout_scored=False,contexts={},macro={},fits=27,
 evidence='reused three-context single-family exploratory evaluation; no independent statistical or novelty claim')
base={m:float(np.mean([c['baseline'][m] for c in r['contexts'].values()])) for m in metrics}
s['macro']['V49']=base
for name,c in r['contexts'].items():
 s['contexts'][name]={'V49':c['baseline']}
 for arm in r['config']['arms']:
  runs=[x for x in c['runs'] if x['arm']==arm]
  assert len(runs)==3 and {x['seed'] for x in runs}=={7,17,27}
  s['contexts'][name][arm]={m:float(np.mean([x['metrics'][m] for x in runs])) for m in metrics}
  s['contexts'][name][arm]['seed_spearman']=[x['metrics']['spearman'] for x in runs]
for arm in r['config']['arms']:
 values=[x for c in r['contexts'].values() for x in c['runs'] if x['arm']==arm]
 s['macro'][arm]={m:float(np.mean([x['metrics'][m] for x in values])) for m in metrics}
 s['macro'][arm]['delta_spearman_vs_V49']=s['macro'][arm]['spearman']-base['spearman']
 s['macro'][arm]['mean_abs_evidence_effect']=float(np.mean([x['mean_abs_internal_evidence_effect'] for x in values]))
 s['macro'][arm]['mean_abs_target_identity_effect']=float(np.mean([x['mean_abs_target_identity_effect'] for x in values]))
 s['macro'][arm]['mean_abs_geometry_effect']=float(np.mean([x['mean_abs_edge_geometry_effect'] for x in values]))
 s['macro'][arm]['evidence_off_spearman']=float(np.mean([x['evidence_off_metrics']['spearman'] for x in values]))
 s['macro'][arm]['target_identity_shuffled_spearman']=float(np.mean([x['target_identity_shuffled_metrics']['spearman'] for x in values]))
 s['macro'][arm]['geometry_shuffled_spearman']=float(np.mean([x['edge_geometry_shuffled_metrics']['spearman'] for x in values]))
 s['macro'][arm]['seed_macro_spearman']={str(seed):float(np.mean([x['metrics']['spearman'] for x in values if x['seed']==seed])) for seed in [7,17,27]}
internal=s['macro']['internal']['spearman']
s['decision']='EXPLORATORY_GAIN_ONLY' if internal>max(s['macro'][a]['spearman'] for a in ['V49','graph_only','late_fusion']) else 'NO_SUPERIORITY_ESTABLISHED'
s['reason']='Even a positive macro result in three previously examined related contexts would require new independent contexts/families and a fresh exact-mechanism prior-art audit.'
(out/'summary.json').write_text(json.dumps(s,indent=2)+'\n')
lines=['# V49 + contact-conditioned GATv2 inside ESM-2: measured-response experiment','',
 '## Implemented change','',
 'Frozen V49 provides the external response baseline, mutation-response memory, policy regime/selection features and allowed-anchor fit evidence. A separate three-fold source-context crossfit estimates mutation-level transfer reliability, excluding the held-out source context from its fit and excluding its calibration anchors from risk evaluation. Reliability is a heuristic, not a calibrated probability.','',
 'The trainable GATv2 receives policy/mutation evidence through contact-specific attention AND edge values inside official frozen ESM-2 8M after layer 3. All graph projections and evidence weights train against measured response residuals. A new mutation-specific readout consumes the final ESM hidden-state change, rather than equating native amino-acid logit margins to the assay. The internal arm has no direct evidence-to-head feature bypass. It returns V49 exactly at zero reliability or no contacts.','',
 '## Fixed experiment','',
 'Three reused structural partner contexts FOS/JUN/ATF2. Each outer model trains on 588 measured mutation responses from the other two structured contexts. V49 baseline sees all 51 other contexts and the same 12 allowed target measurements. The remaining 282 target measurements are scored after fitting. Three seeds, three arms, 100 fixed updates, LR 0.001; no winning seed or checkpoint chosen. No original protected final holdout is scored.','',
 'Structural templates 1FOS, 1JUN and 1T2K have preexisting documented construct/coverage limitations. FOS and ATF2 templates carry one aligned residue mismatch versus assay constructs. They are not exact structures of the assay constructs. All three contexts were studied before this experiment: this is exploratory, not a new sealed confirmation.','',
 '## Results (all seeds averaged)','',
 '| Method | Macro Spearman up | Macro MAE down | Precision at 10 up |',
 '|---|---:|---:|---:|']
for name,v in s['macro'].items():lines.append(f'| {name} | {v["spearman"]:.6f} | {v["mae"]:.6f} | {v["precision_at_10"]:.6f} |')
lines+=['','| Partner | V49 | Internal V49/GATv2/ESM2 | Graph without internal evidence | Late fusion |',
 '|---|---:|---:|---:|---:|']
for name,v in s['contexts'].items():
 lines.append('| '+name+' | '+' | '.join(f'{v[a]["spearman"]:.6f}' for a in ['V49','internal','graph_only','late_fusion'])+' |')
lines+=['','## Causal diagnostics','',
 'Mean absolute score changes over the scored mutations, averaged over all contexts/seeds. Target identity shuffle preserves the graph and geometry while reassigning target ESM states. Edge-feature permutation is not a physically plausible alternative pose.','',
 '| Arm | Remove evidence | Shuffle target identities | Shuffle edge geometry |',
 '|---|---:|---:|---:|']
for arm in r['config']['arms']:
 v=s['macro'][arm];lines.append(f'| {arm} | {v["mean_abs_evidence_effect"]:.8f} | {v["mean_abs_target_identity_effect"]:.8f} | {v["mean_abs_geometry_effect"]:.8f} |')
lines+=['','## Decision','',s['decision']+'. '+s['reason'],'',
 'Known-reference mutation-response predictions only. No newly designed proteins, independent family generalization, structure-prediction improvement, best-model or exact-mechanism novelty claim. Eight focused tests cover calibration-only target inputs, masked source-error exclusions, gradients through real ESM-2 into graph/evidence pathways, single-neighbor response effects, no-contact fallback and zero-reliability fallback.','']
(out/'README.md').write_text('\n'.join(lines).rstrip()+'\n')
print(json.dumps(s,indent=2))
