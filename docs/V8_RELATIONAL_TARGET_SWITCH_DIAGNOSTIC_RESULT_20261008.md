# V8 relational target-switch sequence diagnostic result — 2026-10-08

**Status: `V8_RELATIONAL_DEV_FAIL_CONFIRMATION_NOT_EVALUATED`. Novelty claim: NONE. Relational target-switch architecture: REJECTED under the frozen diagnostic.**

This is the outcome of `docs/V8_RELATIONAL_TARGET_SWITCH_DIAGNOSTIC_FREEZE_20261008.md`. The family-disjoint confirmation partition was **not evaluated** because the predeclared development gate failed. PR #5, PR #6, historical validation data and the original final holdout remain untouched.

## Frozen inputs

The deterministic V8 split contains:

- train: 101 units, 58 mutation/publication cases, 45 mutated-protein families, 92 partner families;
- development: 33 units, 20 cases, 9 mutated-protein families, 19 partner families;
- sealed confirmation: 33 units, 9 cases, 3 mutated-protein families, 13 partner families.

No mutated-protein family or partner family crosses partitions. Split manifest SHA256:
`b7e33745f41a774dccded264aa309e3ad1cc458991c92abc9d1e3af625d80256`.

Frozen ESM-2 8M representations cover 206 protein accessions and all 87 mutation cases. All 87 IntAct WT residue positions exactly matched the resolved UniProt sequence before model fitting. ESM-2 checkpoint SHA256:
`46f002a9870c9bdecd0ea887acb1f9a38a6b561e8f8a6990b679b9d31b928`.

Embedding archive SHA256:
`b2dc3f757c8b213ca54d9973aa7a83669534fe16f19d80b067ebc7fbe647da97`.

## Frozen arms

Three seeds (`7, 17, 27`) were run with the same frozen embeddings and training budget.

- **A partner-blind control:** mutation/protein context only; 32,097 trainable parameters.
- **B independent-partner scorer:** each partner is scored separately as `f(P,m,T1)-f(P,m,T0)`; 42,337 parameters. This is the mandatory MIPPI/PLM-interact-style factorization control.
- **C joint target-switch scorer:** both partners enter one ordered pair network and exact partner-swap antisymmetry is enforced by `g(P,m,T1,T0)-g(P,m,T0,T1)`; 42,719 parameters.

Thus B and C were closely parameter matched; the candidate did not receive a material capacity advantage.

## Development result

Primary metric: equal-connected-component macro binary log loss, lower is better.

Seed-mean development results:

- A partner-blind macro log loss: **0.69505**;
- B independent-partner macro log loss: **0.49196**;
- C joint target-switch macro log loss: **0.52219**.

The predeclared paired connected-component comparison for `C - B` was:

**+0.03023 macro log loss**, bootstrap 95% interval **[+0.00196, +0.06708]**.

The entire interval is above zero. Under the frozen primary metric, the joint relational candidate is reliably **worse**, not better, than independently scoring the two partners and subtracting the scores.

Secondary metrics do not override that result. Seed-mean balanced accuracy was approximately 0.724 for B and 0.754 for C; seed-mean row accuracy approximately 0.747 for B and 0.778 for C. Mean AUROC was approximately 0.848 for B and 0.839 for C. The protocol predeclared macro log loss and a paired component-bootstrap gate as primary specifically to prevent choosing a mechanism post hoc from whichever metric looked favorable.

The partner-blind arm stayed near chance-level log loss (`~0.695`), while the independent-partner scorer learned substantial development signal. This is useful evidence that the public same-mutation/different-partner benchmark contains learnable partner-specific information.

Raw evaluation SHA256:
`347f18153d69deddba3263580d5277e914a87b0fc8a0e4d46bbb39ca096ae2f0`.

## Decision

The frozen rule required C to beat B on development and for the paired component-bootstrap 95% interval to be entirely below zero. The opposite occurred.

**Therefore the V8 joint paired target-switch factorization is rejected.**

The confirmation partition remains unevaluated and cannot be used to rescue the candidate. Do not widen the network, change the primary metric, alter the component split, or add structural predictions after seeing this result and call it the same experiment.

## Scientific consequence

This failure is informative for the architecture search:

1. simply giving a network both partner contexts simultaneously is not enough to create a better mechanism;
2. an independent partner-conditioned mutation scorer already captures the useful signal substantially better than the partner-blind control;
3. that independent factorization is close to established prior art such as MIPPI/PLM-interact and therefore is not our architectural novelty;
4. the attempted relational architecture did not demonstrate an incremental capability beyond that established baseline.

The project should **not** freeze a target-switch architecture on the basis of the IntAct signal.

## Immediate continuation

Preserve this negative result and continue the novelty search. The next candidate must add a scientifically identifiable capability that is neither equivalent to independent partner scoring nor merely another multistate/target-conditioned sequence objective. No novelty claim is authorized by V8.
