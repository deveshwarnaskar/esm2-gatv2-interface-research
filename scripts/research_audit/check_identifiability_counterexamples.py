"""Abstract arithmetic counterexamples, with no biological inputs or model training."""
import json
import math


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def softmax(a):
    x = [math.exp(v-max(a)) for v in a]
    return [v/sum(x) for v in x]


def main():
    # Observed totals are identical for distinct generic/context decompositions.
    quality, shift = 2.0, 4.0
    context = [1.0, -1.0]
    totals = [quality+x for x in context]
    alternative = [quality+shift+x-shift for x in context]
    assert totals == alternative
    assert context[0]-context[1] == (context[0]-shift)-(context[1]-shift)
    # A true context effect can lie in the same direction as a nuisance vector.
    nuisance = [1.0, -1.0, 0.0]
    true_context = [2*x for x in nuisance]
    coef = dot(true_context, nuisance)/dot(nuisance, nuisance)
    projected = [x-coef*q for x, q in zip(true_context, nuisance)]
    assert max(abs(x) for x in projected) == 0
    # Orthogonal logits need not cause zero finite change in expected nuisance score.
    raw = [1.0, 1.0, -2.0]
    assert dot(raw, nuisance) == 0
    prior_logits = [1.0, -1.0, 0.0]
    prior = softmax(prior_logits)
    after = softmax([x+u for x,u in zip(prior_logits, raw)])
    shift_in_expectation = dot(after, nuisance)-dot(prior, nuisance)
    assert abs(shift_in_expectation) > 0.01
    # Fisher orthogonality at the prior cancels the first derivative, but not a finite step.
    def covariance(a, b):
        return sum(w*x*y for w,x,y in zip(prior,a,b))-dot(prior,a)*dot(prior,b)
    coeff = covariance(raw, nuisance)/covariance(nuisance, nuisance)
    fisher_tangent = [u-coeff*q for u,q in zip(raw,nuisance)]
    assert abs(covariance(fisher_tangent, nuisance)) < 1e-12
    fisher_after = softmax([x+u for x,u in zip(prior_logits,fisher_tangent)])
    fisher_finite_shift = dot(fisher_after,nuisance)-dot(prior,nuisance)
    assert abs(fisher_finite_shift) > 0.001
    print(json.dumps({
        "scope": "three abstract categorical states; arithmetic counterexamples only",
        "same_observations_with_distinct_decompositions": totals == alternative,
        "matched_contrast_invariant_to_shared_shift": True,
        "hard_projection_can_erase_true_context_effect": projected == [0.0]*3,
        "euclidean_logit_orthogonality_guarantees_finite_probability_invariance": False,
        "nuisance_expectation_change": shift_in_expectation,
        "fisher_orthogonal_at_prior_first_derivative": covariance(fisher_tangent,nuisance),
        "fisher_orthogonal_at_prior_finite_expectation_change": fisher_finite_shift,
        "fisher_metric_caveat": "Local differential orthogonality is not a guarantee for finite steps at a changed distribution.",
        "interpretation": "These refute general identification claims, not the usefulness of a prespecified constrained hypothesis."
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
