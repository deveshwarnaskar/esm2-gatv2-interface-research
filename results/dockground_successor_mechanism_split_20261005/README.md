# Dockground successor mechanism split — 2026-10-05

Status: **FROZEN SCORE-BLIND COMPONENT SPLIT; NO SUCCESSOR TRAINING HAS RUN.**

This split was materialized only after the score-blind physical-feasibility and domain-aware family gates passed and after `docs/DOCKGROUND_SUCCESSOR_MECHANISM_SPLIT_20261005.md` was committed. No ProteinMPNN probability, successor probability, loss, gradient, or checkpoint output entered the split.

## Frozen result

The 26 clean family components (27 complexes) were ranked only by `SHA256("dockground-successor-mechanism-split-v1|" + family_id)`.

- Development: 6 family components, 7 complexes.
- Train: 20 family components, 20 complexes.
- Component overlap: none.
- Individual complexes were never moved across a component boundary.
- The single two-complex clean family remained intact and happened to fall in development, which is why development contains 7 complexes but 6 equal-weight family components.

The development set is mechanism-selection/stopping data only; it is not independent publication confirmation. The primary analysis therefore remains equal-weight at the family-component level.

## Provenance

- Family components input SHA256: `c4c5b8ace7ebaa2688b2b92b811b156913ae95bc4e3ae6a2faee5b66be90fea5`.
- Physical scan input SHA256: `9ce084487d8f1fc986b7e5560007c78fb8d749594d3d30e97d584364a53822a3`.
- Frozen split-manifest SHA256: `af04715f1407416627a9bb4f6a19816aeb99ff4df1f642d953d430fed97019a8`.
- Split seed: `dockground-successor-mechanism-split-v1`.

The first materialization attempt stopped before producing a manifest because the splitter initially expected shorthand physical-record field names that did not match the frozen scan schema. The contract was corrected to require the actual `pdb_id` field and `PASS_ALL_SCORE_BLIND_PHYSICAL_GATES` status, regression-tested, and then the split was materialized. No model output was read during either attempt.

## Prospective decision boundary

The stop/continue rule was frozen before this manifest existed. Advancement requires, on the six development components, at least 5/6 positive component-level `Delta_pose`, positive equal-component mean, positive 20,000-draw bootstrap lower bound, superiority to the matched `beta=0` arm, weakening under the deterministic target-identity null, and exact null/invariance checks.

Even a pass would not establish novelty or binding success. Because both train and development use Dockground Set 2 decoys, any positive mechanism result still requires a separately frozen family-separated confirmation using a different physical pose/decoy source.

PR #5/#6 negative evidence remains preserved. The original PR #5 validation and final holdout remain outside this split and unscored for successor selection.
