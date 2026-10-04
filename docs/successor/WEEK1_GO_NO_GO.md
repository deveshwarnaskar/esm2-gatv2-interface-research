# Week-1 Go/No-Go Plan

Goal: within one week either freeze a defensible successor mechanism with first mechanistic evidence, or kill it before expensive scaling.

## Gate 1 — final collision audit

Focus narrowly on methods closest to the exact decomposition:

- ProteinMPNN and multichain/fixed-chain modes;
- LM-Design;
- PST;
- RLA;
- Refold;
- LOGICA / likelihood-contrast methods;
- RedNet / multistate or off-target sequence-design work;
- EvoStruct;
- SurfDesign;
- recent target-conditioned inverse-folding and interface-design work.

Deliverables:

- `capability_matrix.csv`;
- `collision_memo.md`;
- DOI/source ledger.

Kill criterion: a prior system already implements the same binder-only vs target-conditioned residue distribution decomposition plus matched pose intervention learning and uses it for sequence generation.

## Gate 2 — freeze an interventional pilot cohort

Each example must contain:

- target sequence/structure;
- binder sequence/backbone;
- identical design mask;
- native/near-native pose `G+`;
- physically plausible wrong pose `G-`;
- family/domain provenance;
- pose provenance and geometry hash.

No model-score-based pose selection.

## Gate 3 — existing-model kill test

Run the strongest practical complex inverse-folding baseline under:

1. binder-only;
2. native target pose;
3. same target in wrong pose.

Primary first baseline: official ProteinMPNN/CA-ProteinMPNN infrastructure already in this repository, followed by fuller complex inverse-folding baselines as feasible.

For residue `i`:

`Delta_i+ = log p_i(y_i | B,T,G+) - log p_i(y_i | B)`

`Delta_i- = log p_i(y_i | B,T,G-) - log p_i(y_i | B)`

Ask whether `Delta_i+ - Delta_i-` is already large, robust and family-generalizing.

If yes, the behavior itself is not enough for a new architecture claim.

## Gate 4 — freeze architecture

Only after Gates 1–3:

- finalize `ARCHITECTURE_SPEC_V1.md`;
- freeze parameter budget;
- freeze data protocol;
- run a second exact-mechanism collision check.

## Gate 5 — minimum implementation

Before training:

- binder-only path must be invariant to target intervention;
- native and wrong poses must produce measurably different interface representations;
- identical inputs must reproduce identical logits;
- global rigid transform of the whole complex must not change predictions beyond tolerance if using invariant/equivariant geometry;
- shuffled target identity control must be supported;
- all result files record git SHA, data hash, pose hash, checkpoint hash, seed and config hash.

## Gate 6 — pilot

Compare:

- full candidate;
- no-counterfactual-loss ablation;
- no-contribution-gate ablation;
- binder-only baseline.

Continue only if the counterfactual mechanism improves the predeclared `D_k` endpoint, not merely reconstruction NLL.

## Gate 7 — confirmation

Use at least three seeds and a prospectively separated family/domain confirmation subset.

Continue only if:

- target-pose effect is directionally consistent;
- confidence interval is compatible with a nontrivial positive effect;
- result is not explained by trivial pose statistics;
- result does not collapse on an unseen decoy source.

The original sealed final holdout remains untouched.
