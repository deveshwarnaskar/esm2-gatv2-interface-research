"""Anonymous categorical counterexamples for the V7 target-centering contract.

No protein inputs, sampling, model fitting, or biological design outputs.
"""
import json
import math


def center(panel):
    means=[sum(row[j] for row in panel)/len(panel) for j in range(len(panel[0]))]
    return [[v-means[j] for j,v in enumerate(row)] for row in panel]


def difference(panel):
    return (panel[0][1]-panel[0][0])-(panel[1][1]-panel[1][0])


def probabilities(logits):
    values=[math.exp(x-max(logits)) for x in logits]
    return [v/sum(values) for v in values]


def main():
    panel=[[1.,2.,0.],[-1.,0.,3.]]
    centered=center(panel)
    before,after=difference(panel),difference(centered)
    assert math.isclose(before,after,abs_tol=1e-12)
    shared=[4.,-2.,1.]
    shifted=[[x+shared[i] for i,x in enumerate(row)] for row in panel]
    assert math.isclose(difference(shifted),before,abs_tol=1e-12)
    expanded=panel+[[3.,-4.,0.]]
    same_context_small=probabilities(centered[0])
    same_context_large=probabilities(center(expanded)[0])
    changed=max(abs(a-b) for a,b in zip(same_context_small,same_context_large))
    assert changed>0.01
    report={'schema_version':1,'scope':'three anonymous categories; arithmetic contract checks only',
            'target_differential_invariant_to_panel_centering':True,
            'target_differential_invariant_to_shared_category_shift':True,
            'same_context_distribution_changes_when_reference_panel_changes':True,
            'max_probability_change_on_panel_expansion':changed,
            'interpretation':'centering is a gauge choice for the contrast objective and introduces reference-panel dependence in categorical outputs',
            'limits':'does not establish biological performance or reject all regularized centered models'}
    print(json.dumps(report,indent=2,sort_keys=True))


if __name__=='__main__':
    main()
