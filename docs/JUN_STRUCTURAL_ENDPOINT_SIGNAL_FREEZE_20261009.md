# JUN predicted-structure endpoint signal gate — freeze — 2026-10-09

**Status: FROZEN BEFORE STRUCTURE/ASSAY SCORING. Novelty claim: NONE. No architecture fit is authorized by this freeze alone. Protected validation/final holdout and V8 confirmation remain SEALED.**

This gate is a genuinely new evidence route after the frozen V19-SR, V19-SR2 and KRAS endpoint failures. It uses the independent JUN/bZIP repeated-partner source, not a re-thresholding of KRAS and not another sequence-only head.

## Frozen source

Use Bendel et al. 2024 (Nature Communications 15:8868), the already-pinned Supplementary Data 3 bytes and partner-sequence table, and all five provenance-selected AlphaFold2-multimer complexes deposited by the authors: JUN/FOS `ma-umsl9`, JUN/JUN `ma-pvzu3`, JUN/BATF2 `ma-dv38s`, JUN/MAF `ma-stsaw`, JUN/DDIT3 `ma-fruyw`.

The five targets are fixed because they are the complete structure set deposited by the source paper. No assay value or model score may choose or drop a target.

## Fixed-backbone structural representation

Download and SHA256-pin the exact five ModelArchive coordinate files. Select JUN/FOS only as the canonical JUN coordinate frame by a deterministic accession-order rule fixed here, not by assay outcome. For every other complex, align the modeled JUN chain onto the canonical JUN chain using identity-matched CA atoms over the common assayed 62-aa segment, then rigidly transform only the partner chain. The canonical JUN backbone is held fixed across all target contexts.

A target context is structurally usable only if the JUN-chain identity mapping is exact over the assayed segment, at least 50 CA pairs are present, aligned JUN CA RMSD is <= 2.0 A, and no transformed partner heavy atom lies within 1.5 A of the canonical JUN backbone N/CA/C/O atoms. No flexible refinement or assay-guided pose editing is permitted.

## Measured endpoint

Use only direct source `fitness`/binding-score measurements for canonical one-amino-acid substitutions. Do not use source-model-derived `ddG_mut`, `glob`, or `spe` as the primary endpoint.

For every mutation measured in all five structure contexts, subtract the corresponding WT JUN binding score within each partner so that the primary value is a same-assay within-partner mutation effect. This is a measured relative interaction score, not kcal/mol.

Define a JUN design position as structurally contacted in a target when any JUN heavy atom at that residue lies within 5.0 A of a partner heavy atom after harmonization. Structure confidence remains explicitly predicted-model provenance; passing this gate does not convert AF2 coordinates into experimental structures.

## Primary statistic

Restrict to mutated positions that are contacted in at least one but not all usable target contexts. For each exact mutation, compare the absolute within-partner mutation effect between contacted and non-contacted target contexts. First average within mutation, then within JUN position, then take an equal-position macro mean:

`S = mean_position( mean_mutation( |effect|_contact - |effect|_noncontact ) )`.

This statistic asks only whether target-specific structural contact localizes partner-differential experimental mutation sensitivity. It is not an architecture score.

## Frozen pass rule

The endpoint gate passes only if all are true:

1. at least 3 of the 5 deposited target contexts pass structural QC;
2. at least 10 assayed JUN positions have a contact/non-contact switch across usable targets;
3. the position-macro point estimate `S` is positive;
4. a deterministic 20,000-resample position bootstrap has a 95% lower bound > 0; and
5. a deterministic 5,000-permutation one-sided test that shuffles contact labels within position has `p < 0.05`.

Bootstrap/permutation seed: `20261009`.

If the gate fails, do not alter cutoffs, target subset, endpoint, resampling scheme or significance threshold and call it the same experiment. Preserve the failure and stop this JUN structural route.

If it passes, the result only authorizes a small structure-conditioned development model with JUN as one-family mechanistic evidence. It does not establish family-generalizing architecture novelty or real binder success.
