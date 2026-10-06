# V5 matched inverse-folding baseline gate — frozen before sequence-model scoring — 2026-10-06

Status: **CONDITIONAL PROTOCOL ONLY. DO NOT SCORE UNTIL V5 POSE GATE PASSES >=5 INDEPENDENT FAMILIES. NOVELTY CLAIM: NONE.**

## Entry condition and split protection

The baseline gate opens only if `scripts/external_data/aggregate_v5_pose_gate.py` returns `V5_POSE_GATE_PASS`. Passing pose families are sorted by frozen family hash; the lowest two family hashes are development and all remaining passing families are confirmation. This split is mechanical and uses no sequence-model score. Historical validation and the original final holdout remain exclusion anchors only.

## Mandatory official baseline

Use official **full-backbone ProteinMPNN v_48_020**, source commit `8907e6671bfbfc92303b5f79c4b5e6ce47cdef57`:

- `protein_mpnn_utils.py` SHA256 `74c8f9b7553422a7a0bbd705874844ee103c8926c2c96f154a87e0b824071e1b`;
- `vanilla_model_weights/v_48_020.pt` SHA256 `c9cb4a671d79604111231f8dbfc7c590e06f1197453b7a6854ac6661a642f5bd`;
- CPU execution, augmentation epsilon 0, eval mode;
- visible-first / queried-position-next / remaining-design-positions-masked-last conditional scoring, using the already reviewed `ProteinMPNNBackboneConditional` semantics;
- identical native binder sequence context and the identical frozen design-position mask for every intervention.

No fine-tuning is permitted.

## Frozen interventions on each passing family

For every frozen design position report the normalized 20-AA log-probability vector under:

1. **P0 binder-only:** native binder backbone/context with target removed.
2. **P1 G+:** native experimental target plus native binder pose.
3. **P1 G-:** the frozen lowest-serial eligible LightDock competing pose; target and binder sequences/backbones remain unchanged.
4. **P1 G0:** the preregistered 50 A no-contact translation. This is a dissociation/null control, not a competing pose.
5. **Target-identity shuffle:** G+ geometry with each target chain's amino-acid identities deterministically permuted within chain using SHA256(`family_id`, `target_identity_shuffle`) as the seed, preserving chain composition and coordinates. Binder sequence/context is unchanged.

A global rigid transform of the full G+ complex is an implementation-invariance check and must reproduce P1 G+ probabilities within numerical tolerance; it is not a biological control.

## Geometry-only controls

For every design position and intervention record, without fitting to sequence labels:

- target C-alpha neighbor count within 8 A;
- target heavy-contact residue count within 5 A;
- total complex C-alpha edge burden and heavy-contact burden;
- native-versus-G- contacted-target-residue Jaccard/change indicator;
- binder pose C-alpha RMSD in the fixed target frame;
- source pose/clash eligibility metrics from the frozen V5 audit.

These are explanatory controls, not amino-acid distributions.

## Reported endpoints

No single endpoint is called binding success. Report:

- complete 20-AA probabilities per design position for P0, G+, G-, G0 and target-identity shuffle;
- native masked NLL for each condition;
- per-position native-residue log-odds `log P_G+(aa*) - log P0(aa*)` and `log P_G+(aa*) - log P_G-(aa*)`;
- full-distribution Jensen-Shannon divergence for G+ vs G-, G+ vs G0, and G+ vs identity-shuffle;
- correlation/sensitivity of distribution change to contact-count changes, reported descriptively rather than selected on;
- per-family effects and deterministic family-cluster bootstrap intervals (10,000 resamples, seed 49317) when at least five passing families are available;
- all development and confirmation families individually, including negative effects.

Native NLL and correct-pose likelihood are not experimental affinity/selectivity labels.

## Additional released methods

After the mandatory ProteinMPNN table is frozen, inspect official LigandMPNN, RedNet and AntiFold releases only for an actually matched input/output comparison. A method is run only if its released weights/code can accept the same protein target/binder geometry, frozen binder positions and return residue probabilities without changing the scientific task. Otherwise write an explicit incompatibility record. No local clone or approximate reimplementation is presented as that method.

## Decision boundary

- If fewer than five V5 families pass the physical pose gate, this protocol remains unexecuted.
- If official full-complex ProteinMPNN already produces the relevant pose/target-distribution behavior, preserve that baseline result and send it to the architecture audit as a possible mechanism collision; do not train a new model just to exceed a convenient point estimate.
- If a structural distribution gap remains, it is still not a demonstrated binding-design gap. The architecture track must combine this evidence with assay-backed mutation/design evidence and exact prior art before authorizing new-model training.
