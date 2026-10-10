"""Verify identities, not biological performance, for pinned residual freeze."""
import json
import numpy as np

rng = np.random.default_rng(20261010)
n, targets, aas = 1000, 9, 20
S = rng.normal(size=(n, targets, aas))
R = rng.normal(size=S.shape)
R -= R.mean(axis=1, keepdims=True)
Y = rng.normal(size=(n, targets))
prior = rng.normal(size=(n, 1, aas))
w, m = 3, 14
DS = S[:, :, m] - S[:, :, w]
DR = R[:, :, m] - R[:, :, w]
E = Y - DS
residual_error = ((DR[:, 0] - DR[:, 1]) - (E[:, 0] - E[:, 1]))
H = S + R
DH = H[:, :, m] - H[:, :, w]
direct_error = ((DH[:, 0] - DH[:, 1]) - (Y[:, 0] - Y[:, 1]))

def softmax(x):
    e = np.exp(x-x.max(axis=-1, keepdims=True))
    return e/e.sum(axis=-1, keepdims=True)

alpha, beta = 0.7, 1.3
centered_S = S-S.mean(axis=1, keepdims=True)
J = alpha*centered_S + beta*R
L_original = prior + alpha*S + beta*R
L_reparam = prior + alpha*S.mean(axis=1, keepdims=True) + J
# A residual shared across partners is invisible to target-switch supervision.
shared = rng.normal(size=(n, 1, aas))
DR_shared = (R+shared)[:, :, m]-(R+shared)[:, :, w]
out = {
    "seed":20261010, "mutation_target_contexts":n*targets,
    "loss_error_max_abs":float(np.max(np.abs(residual_error-direct_error))),
    "MSE_difference":float(np.mean(residual_error**2)-np.mean(direct_error**2)),
    "target_centered_field_max_abs_mean":float(np.max(np.abs(J.mean(axis=1)))),
    "design_probability_max_abs_difference":float(np.max(np.abs(softmax(L_original)-softmax(L_reparam)))),
    "shared_field_target_contrast_max_abs_difference":float(np.max(np.abs((DR_shared[:,0]-DR_shared[:,1])-(DR[:,0]-DR[:,1])))),
    "verdict":"ALGEBRAIC_REPARAMETERIZATION_CONFIRMED; NOT_BIOLOGICAL_VALIDATION",
    "limits":["No trained models or biological labels used.","Does not prove an exact historical prior-art conjunction.","Equivalence of translated errors applies to translation-invariant losses; ordinal/link variants require their own specified audit.","Finite parameterizations and regularizers may differ unless transformed consistently."]
}
assert out['loss_error_max_abs'] < 1e-12
assert out['design_probability_max_abs_difference'] < 1e-12
print(json.dumps(out,indent=2))
