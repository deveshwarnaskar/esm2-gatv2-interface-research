# V8 relational target-switch sequence diagnostic freeze — 2026-10-08

**Status: FROZEN BEFORE MODEL SCORES. Novelty claim: NONE. Final architecture: NOT YET FROZEN.**

This diagnostic follows two durable V7 results: the IntAct same-study sign-reversal family gate passed, while the experimental paired-complex structure gate failed at the RCSB co-occurrence upper bound. The purpose of V8 is to decide whether there is any family-generalizing value in a *joint paired-partner representation* beyond scoring each partner independently. It is a mechanism diagnostic, not a final binder-design experiment.

## Scientific question

For the exact same protein-level amino-acid substitution `m`, IntAct contains cases where the experimental interaction effect is increasing for one partner and decreasing for another partner in the same publication. Existing methods such as MIPPI and PLM-interact already establish partner-conditioned mutation-effect prediction. The unresolved narrower question is:

> Does encoding the two partner contexts **jointly as a target switch** add family-generalizing predictive information beyond an equal-input independent-partner scorer?

A positive answer would only justify further architecture work. It would not by itself establish novelty.

## Frozen cohort

Use only `anchor_tainted = false` sign-reversal units from `results/v7_intact_family_screen_20261008/screen.json`.

The already committed family screen contains:

- 167 clean sign-reversal units;
- 87 clean mutation/publication cases;
- 57 mutated-protein family components;
- 124 partner family components;
- 41 joint connected components linking mutated-protein and partner families.

No Ensembl recovery or family-threshold changes are allowed in V8.

## Leakage-controlled split

Split by the **41 joint connected components** already frozen by V7. No mutated-protein family or partner family may cross partitions.

The split must be generated deterministically before embeddings/model scores using only component membership and SHA256 hashes. Target proportions by sign-reversal units are approximately 60% train / 20% development / 20% confirmation while satisfying:

- confirmation contains >=3 mutated-protein family components and >=4 partner family components;
- development contains >=3 mutated-protein family components and >=4 partner family components where feasible;
- train retains >=5 mutated-protein families and >=8 partner families.

The confirmation partition is sealed after its manifest is generated. Architecture/hyperparameter choices may use train and development only.

## Label construction

For each clean unit we know one `increase_partner` and one `decrease_partner` for the same mutation in the same publication.

To prevent a trivial positional cue, partner order is chosen by a deterministic SHA256 orientation rule that does **not** use the increase/decrease label. The binary label records whether the first presented partner is the experimentally increasing partner.

During training, an optional swapped copy may be used only if the model/loss enforces corresponding label inversion. Development and confirmation use exactly one frozen orientation per unit.

No numeric affinity magnitude is invented from IntAct categorical labels.

## Frozen representations

Use frozen ESM-2 8M representations as a common feature extractor for all learned arms. ESM-2 is a control/foundation component, not the novelty claim.

For the mutated protein:

- global mean-pooled sequence embedding;
- local mutation-centered sequence embedding/window representation;
- WT and mutant amino-acid identities encoded explicitly;
- mutation position normalized by sequence length.

For each partner:

- global mean-pooled ESM-2 sequence embedding.

All learned arms receive the same underlying protein and partner information. No structure is used in V8.

## Frozen arms

### A. Mutation-only / partner-blind negative control

Input: mutated-protein features + mutation identity, but no partner features.

This arm should have no principled ability to determine which of two partners is the increasing one because the mutation is identical on both sides.

### B. Independent-partner scorer — mandatory prior-art baseline

A shared scorer `f(protein, mutation, partner)` produces one scalar for each partner independently. The pair score is:

`S_ind = f(P,m,T1) - f(P,m,T0)`.

This is the strongest minimal control for MIPPI/PLM-interact-style partner-conditioned mutation scoring. It receives both partners, but never lets one partner representation alter the encoding of the other before the final subtraction.

### C. Joint paired target-switch scorer — conditional candidate

A shared pair network receives `(protein, mutation, T1, T0)` jointly and outputs `g(P,m,T1,T0)`. The antisymmetric pair score is constructed as:

`S_pair = g(P,m,T1,T0) - g(P,m,T0,T1)`.

The architecture may use symmetric/antisymmetric feature combinations such as `h1-h0`, `h1+h0`, and pairwise products, but parameter count must be kept within the same order as Arm B. Antisymmetry itself is not claimed novel.

This arm directly represents a **partner switch** rather than subtracting two separately evaluated absolute partner scores.

## Training budget

Use the same frozen ESM-2 embeddings for all arms. Train only small heads on the train partition.

- loss: binary logistic loss on the frozen orientation label;
- seeds: `7, 17, 27`;
- early stopping/hyperparameter selection: development only;
- confirmation: one final evaluation after configuration is frozen;
- no original CIGAT validation/final holdout is opened.

Keep the head small enough that this test measures representation/factorization rather than model scale.

## Primary metric and decision rule

Primary metric: equal-connected-component macro binary log loss on development and then confirmation. Secondary metrics: balanced accuracy, AUROC when defined, and per-component accuracy.

The relational mechanism may advance only if all of the following hold:

1. Arm C improves over Arm B on the development primary metric after seed averaging;
2. the paired connected-component bootstrap 95% interval for `C - B` log-loss difference is entirely below zero on development;
3. after freezing the selected configuration, the same sign of improvement is observed on confirmation;
4. Arm C does not obtain its gain from one dominant connected component or publication.

If the development interval crosses zero, reject the relational mechanism without opening confirmation for model selection.

## What a pass would mean

A pass would show that a jointly encoded target-switch relation contains measurable family-generalizing signal beyond independent partner scoring on the frozen qualitative interaction-specific benchmark.

It would **not** prove:

- a novel architecture;
- binding-affinity accuracy;
- fixed-backbone structural design;
- a normalized 20-AA binder generator;
- wet-lab binder improvement.

Only after a pass would the project justify freezing a 20-AA sequence-design version of the target-switch mechanism and completing the final exact-mechanism audit against multistate/specificity-design prior art.

## What a failure would mean

A failure rejects the paired target-switch factorization as the next architecture route under this data. Preserve the negative result and immediately search the next narrower mechanism; do not increase model size or reopen family thresholds post hoc.
