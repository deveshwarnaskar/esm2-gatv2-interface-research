# Dockground successor mechanism split and stopping protocol — 2026-10-05

Status: **pre-score / pre-training protocol**. This freezes the bounded mechanism-development split and decision rules. It is not a novelty claim and does not authorize use of the original PR #5 validation or final holdout.

## Entry condition

This protocol may run only after the score-blind physical-feasibility and domain-aware family gates have passed.

Frozen family-screen input:
- `results/dockground_successor_family_screen_20261005/family_components.json`
- SHA256 `c4c5b8ace7ebaa2688b2b92b811b156913ae95bc4e3ae6a2faee5b66be90fea5`
- 26 clean transitive complex-family components containing 27 complexes.

Frozen physical-record input:
- `results/dockground_successor_feasibility_20261005/scan_records.jsonl`
- SHA256 `9ce084487d8f1fc986b7e5560007c78fb8d749594d3d30e97d584364a53822a3`
- only records with status `PASS_ALL_SCORE_BLIND_PHYSICAL_GATES` are eligible.

No model probability, loss, gradient, checkpoint result, or architecture score may enter split construction.

## Deterministic component split

The unit of splitting is the clean **family component**, never an individual complex.

For each clean component with frozen `family_id`, compute:

`rank = SHA256("dockground-successor-mechanism-split-v1|" + family_id)`

Sort ascending by this hexadecimal rank.

- first 6 components -> `development`
- remaining 20 components -> `train`

All member complexes of a component inherit the same split. No component may be dropped, moved, or duplicated after ranks are computed. The one two-complex clean component therefore stays intact.

The 6 development components are used only for bounded mechanism selection/stopping. They are not an independent publication confirmation set. The 20 training components may be used for optimization. The original PR #5 validation and final holdout remain sealed.

## Frozen V0 mechanism

The bounded pilot tests the already-documented candidate only:

- strict target-free binder-only inverse-folding foundation;
- target/interface branch produces an explicit centered 20-amino-acid logit residual;
- conditioned losses do not update the binder-only foundation by default;
- no cross-interface edges -> exact zero residual;
- matched `G+` and physically screened `G-` are the central intervention;
- interface design positions are the frozen `G+` binder-interface positions already carried by the physical manifest.

Do not add a new generic ESM-2+GATv2 architecture, docking classifier, scalar utility gate, or cosmetic fusion variant during this pilot.

## Target-identity null

At fixed `G+` geometry, create a deterministic within-target sequence permutation that preserves target length and amino-acid composition but destroys residue-to-coordinate identity.

For each example, order target residue indices by:

`SHA256("dockground-target-null-v1|" + example_id + "|" + zero_based_index)`

Assign the original target amino acids to positions in that order. If the permutation is accidentally the identity, rotate the permuted sequence by one position. Geometry and binder inputs remain unchanged.

This is a chemistry/identity null, not a biologically realistic alternative target.

## Required pilot arms

At minimum preserve results for:

1. binder-only foundation `P0`;
2. residual model without counterfactual ranking loss (`beta = 0`);
3. residual model with the frozen counterfactual ranking loss;
4. target-identity-null evaluation of arm 3 at fixed `G+` geometry;
5. no-cross-edge null;
6. full-backbone ProteinMPNN matched-pose baseline already frozen separately.

Hyperparameters, seeds, epoch budget, margin, and loss weights must be fixed in a separate implementation config before the first development score is read. No adaptive architecture changes are allowed after development scoring starts.

## Primary mechanism endpoint

For each design residue `i`:

`U_i(G) = log P_G(y_i) - log P0_i(y_i)`

and

`Delta_pose_i = U_i(G+) - U_i(G-)`.

Aggregate first within complex, then at family-component level. The primary development statistic is the equal-component-weight mean `Delta_pose`.

## Prospective continue / stop rule

Advance this mechanism to a later **independent, different-decoy-source confirmation** only if all conditions hold on the 6 frozen development components for the counterfactual arm:

1. at least 5/6 component means have `Delta_pose > 0`;
2. the equal-component-weight mean `Delta_pose > 0`;
3. a deterministic 20,000-draw component bootstrap has 95% lower bound `> 0`;
4. the counterfactual arm has a larger mean `Delta_pose` than the otherwise matched `beta = 0` arm;
5. target-identity permutation reduces the mean realized `G+` target contribution relative to native target identity;
6. no-cross-edge residual is exactly zero, and binder-only outputs are invariant to target/pose interventions by construction/tests.

If any condition fails, preserve the negative result and stop scaling this mechanism. Do not rescue it by changing the claim, margin, split, threshold, architecture depth, hidden width, or target-null definition after reading development outcomes.

## Scope boundary

Passing this bounded pilot would show only that the explicit residual learned the controlled **backbone-level matched-pose sequence contribution** on this development set. It would not establish novelty, affinity, binding free energy, docking success, target selectivity, or experimental binder function.

Because train and development use Dockground Set 2 decoys, this pilot cannot satisfy the required unseen-decoy-source generalization claim. A later positive result must be confirmed on a separately frozen family-separated cohort with a different physical pose/decoy source before any strong publication claim.

PR #5/#6 negative evidence remains preserved. The original PR #5 validation and final holdout remain untouched.
