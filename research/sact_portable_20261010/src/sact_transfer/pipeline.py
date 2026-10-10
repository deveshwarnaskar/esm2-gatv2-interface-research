"""Explicit data contract: complete source landscapes and target support only."""
from __future__ import annotations
import numpy as np
from .operator import transfer_landscape
from .distribution import AMINO_ACIDS,tilt_distribution

FIELDS={'schema_version','amino_acid_order','wild_type_amino_acids','score_semantics',
        'sibling_landscapes','calibration_indices','target_calibration',
        'sequence_distances','tau','beta','prior','strength'}

def predict(payload: dict):
    """Predict scores and 20-AA probabilities without target query outcomes.

    Flat calibration indices refer to (position*20 + AA index). Every source
    supplies a full (positions,20) measured/explicitly anchored score table.
    Hyperparameters are caller-frozen; this function does not train/select them.
    """
    if not isinstance(payload,dict) or set(payload)!=FIELDS:
        raise ValueError('Input must contain exactly the documented support-only schema fields')
    if payload['schema_version']!=1 or payload['amino_acid_order']!=AMINO_ACIDS:
        raise ValueError('Unsupported schema version or amino-acid order')
    if not isinstance(payload['score_semantics'],str) or not payload['score_semantics'].strip():
        raise ValueError('Explicit score semantics required')
    X=np.asarray(payload['sibling_landscapes'],dtype=np.float64)
    if X.ndim!=3 or X.shape[0]<1 or X.shape[1]<1 or X.shape[2]!=20:
        raise ValueError('Sources must have shape (siblings, positions, 20) including explicit WT')
    wt=payload['wild_type_amino_acids']
    if not isinstance(wt,str) or len(wt)!=X.shape[1] or any(a not in AMINO_ACIDS for a in wt):
        raise ValueError('One canonical WT amino acid is required per position')
    scores,w=transfer_landscape(X.reshape(X.shape[0],-1),payload['calibration_indices'],
        payload['target_calibration'],payload['sequence_distances'],tau=payload['tau'],beta=payload['beta'])
    scores=scores.reshape(X.shape[1],20)
    probability=tilt_distribution(payload['prior'],scores,strength=payload['strength'])
    return {'schema_version':1,'amino_acid_order':AMINO_ACIDS,'wild_type_amino_acids':wt,
        'score_semantics':payload['score_semantics'],'predicted_scores':scores.tolist(),
        'sibling_weights':w.tolist(),'amino_acid_probabilities':probability.tolist(),
        'parameters':{'tau':float(payload['tau']),'beta':float(payload['beta']),'strength':float(payload['strength'])},
        'access':{'complete_siblings':int(X.shape[0]),'positions':int(X.shape[1]),'target_calibration_count':len(payload['calibration_indices']),'target_query_outcomes_accepted':False},
        'status':{'software':'RESEARCH_PROTOTYPE','operator_novelty':'NONE',
                  'design_distribution_empirical_validation':'NOT_ESTABLISHED',
                  'de_novo_binder_success':'NOT_ESTABLISHED',
                  'single_sibling_weighting_degenerate':X.shape[0]==1}}
