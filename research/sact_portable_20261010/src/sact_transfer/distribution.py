"""Standard exponential tilting; this is not a novel design mechanism."""
from __future__ import annotations
import numpy as np

AMINO_ACIDS = 'ACDEFGHIKLMNPQRSTVWY'

def tilt_distribution(prior, effect_scores, *, strength: float):
    """Return p(a) proportional to prior(a)*exp(strength*effect_score(a)).

    Both arrays require all 20 entries in AMINO_ACIDS order at every position,
    including explicitly supplied WT scores. No 19-to-20 imputation is performed.
    Strength must be fixed outside query/final evaluation. Scores retain the
    caller's experimental assay semantics; they are not assumed to be affinities.
    """
    p=np.asarray(prior,dtype=np.float64);s=np.asarray(effect_scores,dtype=np.float64)
    strength=float(strength)
    if p.ndim!=2 or p.shape[0]<1 or p.shape[1]!=20 or s.shape!=p.shape:
        raise ValueError('Expected matching nonempty position-by-20 prior and score arrays')
    if not np.isfinite(p).all() or not np.isfinite(s).all() or np.any(p<0):
        raise ValueError('Prior and scores must be finite; prior must be nonnegative')
    if not np.allclose(p.sum(axis=1),1.,rtol=0.,atol=1e-10):
        raise ValueError('Every prior row must sum to one')
    if not np.isfinite(strength) or strength<0:
        raise ValueError('Strength must be finite and nonnegative')
    if strength==0:return p.copy()
    # Center on supported AA entries before scaling: gauge-invariant and stable.
    support=p>0
    offset=np.max(np.where(support,s,-np.inf),axis=1,keepdims=True)
    with np.errstate(over='ignore',invalid='ignore',divide='ignore'):
        z=np.where(support,np.log(p)+strength*(s-offset),-np.inf)
    if np.isnan(z).any() or np.isposinf(z).any():
        raise ValueError('Nonfinite positive/NaN tilted logits')
    z-=z.max(axis=1,keepdims=True);weights=np.exp(z)
    return weights/weights.sum(axis=1,keepdims=True)
