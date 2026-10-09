# V12 usefulness and endpoint claim audit — 2026-10-08

V12 has no demonstrated large practical benefit. Its saved one-epoch reconstruction smoke does not establish better de novo design, folding, physical properties or docking. Its historical originality remains unproved separately. The negative advancement decision remains in force.

## Architecture and capability

The current candidate is a registration-contrast adapter inside frozen ESM2. It constructs a shared pairwise message table for incoming features and geometry slots, then subtracts the table-wide mean from the mean of its observed diagonal. A zero-start scalar gate adds this residual to intermediate representations. This construction was independently checked in the preceding registration audit; its generic mathematical ingredients have prior art.

At source commit `3530b3bc7e813a160fba223321f9a0b662b0aa22`, `src/interface_esm/model.py` (Git blob `fd3c767cebbcdb0a7d255903cfc13b81e17b3ff9`) defines:

```python
forward(binder_tokens, target_tokens, graph: InterfaceGraph) -> Tensor
# Returns [1, Nb+2, vocabulary] ESM logits.
```

The forward method validates an already supplied graph, applies the adapter through an internal hook, and returns the frozen backbone's vocabulary logits. It does not return coordinates or search for a docking pose. Supplying geometry as an input does not demonstrate the ability to infer unknown geometry. This conclusion is specific to the inspected component contract, not a claim that every repository utility or every possible future pipeline has the same scope.

## Measured effect, with correct units

The source is the published result at the same commit, `results/v12_nested_smoke_20261008_3196a8ba/result.json`; Git blob `e1bdf0868e2cd4ca82ee8090300052f8b52f89b3`, SHA-256 `c7a102e47d10eae12263589a176dc6d81ce01f0a324baab2707db7782a5d6de1`. The new audit verifies both hashes and recomputes family-macro NLL, top-1 and top-5 from saved family aggregates. It verifies the saved convention that perplexity equals the exponential of macro NLL.

| Saved family-macro metric | Frozen base | V12 actual registration |
|---|---:|---:|
| NLL, natural-log units | 2.7799620792715256 | 2.7799609299513985 |
| Perplexity | 16.118409714600183 | 16.118391189398128 |
| Top-1 reconstruction accuracy | 12.19084546266996% | 12.19084546266996% |
| Top-5 reconstruction accuracy | 49.28156191674974% | 49.28156191674974% |

V12 minus base NLL is approximately `-1.14932012707e-6`. The relative perplexity reduction, computed as `-100 * expm1(delta_NLL)`, is approximately **0.000114931947%**. This is a transformation of the reconstruction loss, not an improvement percentage for a protein's quality, function or physical behavior. Top-1 and top-5 changes are both zero percentage points at saved precision.

The saved family bootstrap interval for V12 minus base NLL is `[-2.80945965090e-6, +4.65350227631e-7]`, which includes zero. This audit reads that interval; it does not reproduce the bootstrap or estimate variation across training seeds.

V12 minus the standard adapter NLL is `-2.08497443488e-6`. The registration-utility gain over the standard adapter is `4.57959053790e-7`, versus the predeclared minimum `0.005`: approximately 0.00915918% of the required gain. The saved rule therefore remains **do not escalate**. The standard comparator's point estimate is slightly worse than the frozen base, so reporting only V12 versus standard would conceal relevant context.

This was one seed and one epoch on a train-derived nested development slice: 74 examples, 43 family groups and 179 masked positions. It is not independent confirmation. The protected-data exclusion flag is saved in the source, but this audit does not independently certify split membership. No holdout is opened.

## Why reconstruction cannot establish perfection

For an anonymous four-class prediction with true class 0, both distributions below have exactly the same NLL, because both assign probability 0.4 to the true class:

| Distribution | Probabilities | Top prediction | Correct? |
|---|---|---:|---|
| A | [0.4, 0.3, 0.2, 0.1] | 0 | Yes |
| B | [0.4, 0.5, 0.05, 0.05] | 1 | No |

A second counterexample improves true-class probability from 0.35 to 0.4, and therefore improves NLL, while changing a correct top prediction to an incorrect one. These generic categorical examples are executable in the new audit script. They prove that NLL alone does not determine even top-1 accuracy. They are not simulations of biological outcomes.

The connection from reconstruction to a physical endpoint requires separate evidence. A mathematical property of the adapter, or novelty of its arrangement, cannot substitute for that evidence.

| Claim | Current defensible status |
|---|---|
| Large reconstruction improvement | Unsupported; tiny point estimate, reported interval includes zero |
| Improved reconstruction top-1 or top-5 | No change in the saved macro results |
| Better de novo designs or folding | Not established by this smoke |
| Better physical properties or experimental behavior | Not evaluated by this smoke |
| Generate or perfectly recover a docking pose | Outside the inspected forward output contract; no demonstrated accuracy |
| Original architecture | Historical priority unproved; generic operator has prior art |
| Useless in every setting forever | Also unproved; this result is limited to the saved smoke |

For context, the AlphaFold 3 primary paper explicitly documents remaining coordinate prediction failures and model limitations. A separate primary complex-prediction assessment also reports incorrect predictions. These are reasons to reject a universal perfection claim; neither paper estimates this adapter's benefit.

Primary sources inspected:
- Abramson et al., Nature (2024), [Accurate structure prediction of biomolecular interactions with AlphaFold 3](https://www.nature.com/articles/s41586-024-07487-w), particularly “Model limitations”.
- Genz et al., Protein Science (2025), [Assessing scoring metrics for AlphaFold2 and AlphaFold3 protein complex predictions](https://onlinelibrary.wiley.com/doi/10.1002/pro.70327), benchmark results.

## Continuation decision

Retain V12 as a rejected advancement candidate and retain all preceding negative results. Do not expand its fit, open the sealed confirmation data, or present a changed threshold as validation of the original claim. The current checkpoint supports further generic mathematical and prior-art research; it does not support presenting V12 as a validated design or docking tool.

A successor would need a precise mathematical claim, comparisons with the closest existing operators and a counterexample-driven mechanism check before any practical benefit could be claimed. Whether such a successor can be found is uncertain. No groundbreaking or perfect architecture has been established.

## Reproduction

```bash
python scripts/research_audit/audit_usefulness_claims.py \
  --input /path/to/published/pinned/result.json \
  --output /tmp/usefulness_claims.json
```

The exact input is available at the pinned repository commit above; the script rejects altered bytes. The committed aggregate output is `results/evidence_identifiability_audit_20261008/usefulness_claims.json`. This checkpoint performs no training, sequence generation, new model predictions or dataset acquisition.
