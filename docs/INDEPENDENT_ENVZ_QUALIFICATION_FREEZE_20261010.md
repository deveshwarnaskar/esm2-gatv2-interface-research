# Independent EnvZ data-geometry qualification (2026-10-10)

Own branch: research/independent-envz-identifiability-audit-20261010.
Base: 10751f2e7ef9221c516029962d4b217b6f5f22bc.
Read-only concurrent checkpoint: a71a750d710790508e1f060a26e72b25554064c4 (V40).
Author source: d-ghose/laub@a78399cb50b44e9432c05757392d110845b579aa.
Paper: DOI 10.1073/pnas.2221163120, PMC10160972.

This is source qualification and mathematical identifiability analysis, not a prediction experiment.
No architecture is proposed and no outer prediction scores will be computed.

Frozen rules:
1. Verify author index_variant_pairs.csv against its immutable Git blob. Do not infer mutation identity from a CSV row number.
2. Verify the supplement archive and S07-S09 hashes against the published V40 audit.
3. Read the named index field only; validate integer uniqueness and coverage against author variant mapping. Never use the unnamed pandas serialization index as a join key.
4. Infer the consensus wild type from the complete author mapping; require 60 residues, exactly 1140 unique canonical single substitutions, 60 stop substitutions and one wild type. Record classification counts; do not rank or optimize substitutions.
5. Join the three assay tables by verified mapping index and count common canonical single substitutions and complete 19-substitution positions. Report missing entries without imputation.
6. Source notebooks and article supplement labels must support the index meaning and partner labels. Record unresolved contradictions; abort qualification if provenance cannot be established.
7. Assess the specified nested partner validation before any model run. With P=3 partners, one outer held-out partner and one inner held-out training partner leave P-2=1 sibling. For normalized softmax transfer, w_1=exp(z_1)/exp(z_1)=1 for every tau and beta. Its predictions cannot select tau/beta. Nearest/KNN/consensus coincide in this inner geometry. ON/OFF assay conditions do not create six independent molecular partners.
8. An identifiable nested search for source-weight parameters requires at least two siblings inside inner validation (P>=4), or independently frozen parameters from another family. Neither outcome relabeling nor query tuning is permitted.
9. Therefore the requested nested adaptive-weight confirmation must ABORT before scoring if there are exactly three genuine partners, even if mutation joins pass. A future fixed-parameter transport test would require a separate preregistration, and cannot establish new operator novelty.
10. Preserve all earlier results, PRs and the protected final holdout. No protected data will be accessed.

Qualification metrics are cohort/provenance counts only. Predictive metrics and bootstrap CIs: NOT COMPUTED. This must not be recorded as an empirical architecture FAIL or PASS.
