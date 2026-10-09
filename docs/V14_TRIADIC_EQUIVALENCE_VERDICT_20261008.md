# V14 triadic route: independent equivalence verdict — 2026-10-08

**Decision: the added category-axis centering does not create a different relative-category prediction function under the stated shared-tensor, scalar-gate and restricted-softmax conditions. The complete composition remains unproved historically and untested empirically.**

This finding is an operator-level equivalence, not a biological result. It does not identify the triadic proposal with the original hidden-state V12 architecture or with the separate local-swap V14 implementation.

## Two routes share the V14 name

| Route | Pinned branch/head | Actual state |
|---|---|---|
| Local-swap registration evidence | `research/v14-local-swap-registration-20261008`, `8a44de502119654b30028454c8ee7cdb70938169` | Production component and separately frozen smoke protocol; no new saved performance result at inspected head |
| Triadic registration logits | `research/v14-triadic-registration-logits-20261008`, `5fdacbe97a739c1d93cddcef7669ed33612d1f75` | Production component now added; reported software passes, no saved fitted performance result at inspected head |

The earlier current-architecture document describes the local-swap route. A newer commit on the triadic route does not establish that it replaces the local-swap implementation. Preserve both branches and describe them explicitly.

The initial proposal and verifier were audited at `b9d5d7bcbaf5ace31cbe0c855207a2b17ad198f5`. During readback, the concurrent route advanced to `5fdacbe97a739c1d93cddcef7669ed33612d1f75`. Source inspection of `src/interface_esm/triadic_logits.py`, blob `9c43ea4545bbbb8204efbf4122d3a70f61a62fe1`, confirms category centering, diagonal mean pooling and one shared scalar gate, followed by a second redundant subtraction of the residual category mean. The equivalence conditions still apply. The wrapper returns vocabulary logits and takes a supplied graph.

The new implementation-gate document, blob `fe7414d70d17c510afd492d0e714bc46f315bfe7`, reports seven focused tests and 160 repository tests with three skips. These are concurrent reports, not independently rerun here. Adding production code changes the route's implementation status; it does not remove the mathematical qualification or establish practical benefit.

Initial triadic proposal/verifier source pins:
- `docs/V14_TRIADIC_REGISTRATION_LOGIT_AUDIT_20261008.md`: Git blob `b9e4279157718d2fcfcbd84b47021997edb5cdf0`.
- `scripts/research_audit/verify_v14_triadic_registration_logits.py`: Git blob `1fd4f097a0768557a2e281dd0fa06a48cd9a4561`, SHA-256 `0b61b5460bd4c7bc7b377dc5fb34ec1cb1fb4e182c5506b61c62ac124a7e23ed`.
- `results/v14_triadic_registration_logits_20261008/sanity.json`: Git blob `70f9fe1589d79d2dd5cf96188e604b742a364820`.

The inspected verifier uses anonymous random arrays. Its pinned source was hash-verified and executed without a model. All seven saved assertions reproduced; maximum numerical difference from the saved report was `2.77555756156e-17` under tolerance `1e-12`. This reproduces its positive sanity examples; it does not establish originality or physical benefit.

## Exact observable equivalence

Let E be an arbitrary anonymous `C x M x M` score tensor. Write Hc for subtraction of the category mean, and Ht/Hg for subtraction of the other two axis means. Let P average the observed diagonal over the last two axes.

Define the two-axis readout `r2 = P(Ht Hg E)` and the proposed three-axis readout `r3 = P(Hc Ht Hg E)`.

Because the same linear pooling is applied independently to every category, Hc commutes with P:

`r3 = Hc r2 = r2 - mean_c(r2) * 1`.

For any baseline category logits b and a single scalar gate lambda shared across the normalized categories:

`softmax_C(b + lambda*r3) = softmax_C(b + lambda*r2)`.

The difference is a common logit shift. Therefore all restricted category probabilities, rankings and per-category negative log likelihoods are identical. Any differentiable shared parameterization of the same tensor yields the same restricted loss as a function of its parameters, apart from floating-point implementation effects. Five anonymous finite-directional-derivative checks support this consequence.

The theorem holds pointwise and does not depend on a training dataset. It requires the same tensor/scorer and shared scalar gate. It is not a claim that independently chosen scorer parameterizations, nonlinear intermediate transformations or different normalization domains train identically.

Three-axis purification genuinely removes more components from the raw tensor. Under this output contract, the extra removal is a choice of representative for the logits; it does not strengthen the relative-category prediction restriction. This is the specific distinction missing from the original seven-assertion verifier.

## Normalization boundary matters in this repository

Source inspection at the triadic head finds two different contracts:

| Existing function | Normalization |
|---|---|
| `canonical_log_probs` in `src/interface_esm/baselines.py`, blob `dcc1bc5884b3cdbbdba4183766cbc987c91bfd36` | Restricted canonical-category normalization |
| `masked_loss` in `src/interface_esm/objectives.py`, blob `6f9043d777bca9b18911dab7ff83b1c897dbdb71` | Full-vocabulary cross entropy |

If only a subset of a larger vocabulary receives the correction, subtracting a common shift from that subset changes its probability mass relative to the uncorrected entries. The equivalence theorem therefore does **not** prove identical full-vocabulary training trajectories.

The independent anonymous witness has `r2=[1,1,1]` and `r3=[0,0,0]`. Restricted probabilities are identical, but with two extra uncorrected entries the corrected subset masses are approximately 0.784953701499 and 0.644459173731. Full-distribution probabilities differ by as much as 0.112702446606, and a full-vocabulary NLL differs by approximately 0.197213262335.

Thus a future full-vocabulary training difference could be caused by category-group mass allocation; it would not by itself demonstrate a new relative-category registration mechanism. No new production training recipe is introduced here.

## Purity is not complete interaction detection

For M greater than one, the pure three-axis tensor space has dimension `(C-1)(M-1)^2`. The observed diagonal pooling maps it to a zero-sum C-vector with rank `C-1` and kernel dimension:

`(C-1) * ((M-1)^2 - 1)`.

Surjectivity follows by multiplying any zero-sum category vector by the centered identity table, whose mean diagonal is nonzero. The dimension formula follows from rank-nullity.

The verifier checks these ranks on 12 combinations. An explicit nonzero pure tensor of norm `sqrt(12)` pools to the zero vector. This proves that a nonzero pure three-way interaction need not survive the readout. The concurrent assertion that one genuine example survives is correct as an existence example; it does not cover every genuine interaction.

## Independent verification and decision

`audit_category_centering_equivalence.py` tests five seeds, category counts 2/4/7, neighborhood sizes 1–6 and four scalar gates: **360 probability checks**. Maximum probability error is `2.22e-16`; maximum log-probability/NLL error is `8.88e-16`. Twelve rank checks and five finite-directional-derivative checks pass. A deterministic repeat matches the committed output.

Reproduce:

```bash
python scripts/research_audit/audit_category_centering_equivalence.py \
  --output /tmp/category_centering_equivalence.json
```

Generic interaction purification is prior art: Lengerich et al., AISTATS 2020, [Purifying Interaction Effects with the Functional ANOVA](https://proceedings.mlr.press/v108/lengerich20a/lengerich20a.pdf), Sections 3–5. The category-centering equivalence above is an independent deduction from the proposal's linear pooling and the softmax definition; it is not a theorem claimed from that paper. Neither establishes an identical historical domain-specific composition.

Do not advance the triadic route on the rationale that the extra category-axis centering alone creates a stronger relative-category predictor. Retain its source and positive mathematical results with this qualification. Its specification and production component now exist; validated historical originality and practical benefit remain unproved.

Both routes now have implemented components under assessment. The local-swap route retains its preceding local-normalization, antisymmetric-kernel and prior-operator qualifications; the triadic route retains the category-centering equivalence qualification. There is still no saved successful V14 performance result at either inspected head. V12's failed advancement rule and V13's rejected exact normalizer remain preserved.

No model fit, new domain prediction, sequence generation, dataset acquisition or protected holdout access occurred in this continuation. Torch production suites were not rerun. This checkpoint completes the mathematical evidence gap identified here; it does not complete scientific validation of an architecture.

## Triadic empirical update — 2026-10-08

The triadic route subsequently published a negative smoke at 2c5711d8218efa6dc465d75e5ed3e4cd6f7d4de2. Independent hash-pinned arithmetic reproduces its frozen do-not-escalate decision: V14 minus standard actual NLL +0.000845019509 passes the +0.02 maximum, but registration-utility gain -0.000025829490351 fails the required +0.005 minimum. V14 versus base top-1/top-5 are unchanged; base NLL difference is approximately +4.87e-9 with a reported interval including zero. The source uses a separate 234/58 train-derived split and 49 evaluation family groups. No bootstrap or split-membership certification was performed here.

The triadic route is now implemented but empirically rejected for escalation under its frozen recipe. The category-centering equivalence remains a separate mathematical finding and is not established as the cause of failure. The local-swap V14 route remains distinct. See [V14_TRIADIC_SMOKE_INDEPENDENT_VERDICT_20261008.md](V14_TRIADIC_SMOKE_INDEPENDENT_VERDICT_20261008.md).
