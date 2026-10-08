# V9 PDZ nuisance-projection stress-test freeze — 2026-10-08

**Status: FROZEN BEFORE POSITION-LEVEL PROJECTION RESULTS. Novelty claim: NONE. Architecture training: NOT AUTHORIZED.**

This is a falsification-oriented diagnostic for the narrower nuisance-orthogonal successor proposed after the broad `P0 + target residual + quality branch` mechanism was rejected as a novelty claim. It does not reopen V5/V6/V7/V8, PR #5/#6, historical validation data, or the original final holdout.

## Why this test exists

The surviving projection hypothesis proposes that a target-dependent amino-acid logit field should be prevented from expressing generic protein-quality directions, for example by projecting the raw target field out of a quality nuisance subspace. The independent evidence audit identified a basic risk: real target-difference signal can overlap a measured quality direction, so a hard projection can erase genuine context information rather than merely remove nuisance.

The public PDZ diagnostic is suitable for a direct data-geometry stress test because, for the same protein-level single substitution, it contains two binding-context phenotypes plus an original-background abundance phenotype. It is still only one coarse PDZ family and is not family-generalization evidence.

## Frozen source

Reuse only the exact source bytes and joins already pinned by the independent PDZ audit:

- source code commit `657054dda770465c108869e2b68e7035713c14b4`;
- Zenodo record `15978782`;
- original-background single-mutant tables only;
- same substitution, exact full AA sequence, and library block join;
- direct measured `fitness_norm` abundance and both direct target-context `fitness_norm` values;
- no inferred folding-energy labels, modified backgrounds, double-mutant inference, model scores, or protected holdouts.

The previously verified direct triple cohort contains 378 PSD95-PDZ2 substitutions and 1,200 NHERF3-PDZ1 substitutions. These counts are source context, not selection criteria for the position-level result.

## Frozen per-position construction

For every `(domain, block, WT residue position)`:

1. Collect canonical single-AA alternatives for which abundance and both target-context phenotypes are all present.
2. Keep a position only if at least **15 distinct mutant amino-acid alternatives** are observed. The WT category is not inserted as a fabricated measurement.
3. Define the measured target contrast for each alternative as `d(a) = y_target1(a) - y_target2(a)`.
4. Define the measured quality proxy as `q(a) = abundance(a)`.
5. Mean-center `d` and `q` across the observed alternatives at that position.
6. If either centered vector has effectively zero norm, mark the position degenerate and exclude it from projection summaries while preserving its count.

The primary geometry is deliberately the simplest uniform categorical Euclidean geometry over observed alternatives. It is **not** claimed to reproduce a ProteinMPNN-induced Fisher metric. A positive result here cannot validate the final projection architecture; a large overlap is instead a warning that measured target contrast and measured quality are not cleanly separable even before choosing a learned prior metric.

## Frozen diagnostics

For each eligible nondegenerate position compute:

- signed Pearson correlation between `d` and `q` across alternatives;
- squared cosine overlap `c2 = (d·q)^2 / ((d·d)(q·q))`;
- residual `d_perp = d - q (q·d)/(q·q)`;
- fraction of target-contrast L2 energy retained by the hard one-direction projection, `retained = ||d_perp||^2 / ||d||^2 = 1-c2`;
- Spearman rank correlation between original `d` and projected `d_perp`;
- whether the top-ranked alternative under `d` is preserved after projection;
- top-3 set Jaccard similarity before versus after projection.

Aggregate with equal weight per residue position. Report domain/block strata separately as well as the pooled equal-position summaries. Bootstrap **residue positions** 10,000 times with seed `20261008` for the equal-position mean retained-energy fraction and mean rank correlation.

## Predeclared interpretation

This is a stress test, not a novelty gate. Use these rules before seeing position-level outcomes:

- If fewer than **20 nondegenerate positions** satisfy the >=15-alternative criterion, call the diagnostic underpowered and do not use it to select the architecture.
- If at least **25% of eligible positions** have `c2 >= 0.25` (meaning a single measured abundance direction overlaps at least 25% of the target-contrast energy), classify hard quality projection as facing a **material signal-erasure risk** on this source.
- If the pooled median retained-energy fraction is below **0.80**, classify the one-direction hard projection as **not empirically benign** on this source.
- If top-ranked alternative preservation is below **0.70**, record that a hard projection can materially alter the amino-acid decision itself rather than only its scale.

No threshold authorizes a novelty claim. A benign outcome would only keep the projection idea alive for a later prior-metric and family-separated test. A risk outcome is sufficient to reject claims that the hard constraint is biologically harmless “by construction”; it does not prove that all constrained models are useless.

## Collision boundary

Orthogonality/projection, Fisher geometry, stability/function decomposition, experimentally guided inverse folding, partner-specific mutation prediction, and target-aware 20-AA logits all have prior art. A recent 2026 protein-language-model fitness preprint additionally applies orthogonal projection to remove biochemical feature effects from PLM representations. Therefore this experiment tests whether the **specific nuisance-removal mechanism is scientifically tenable**, not whether orthogonal projection itself is new.

## Next action after this test

If material signal-erasure is observed, do not rescue the candidate by changing the metric after the result. Preserve the negative and move to a mechanism that marginalizes or conditions on nuisance without forcing genuine target-specific directions to zero. If the diagnostic is benign, the next required step is still a frozen measured-control, family-separated comparison against an equal-capacity unconstrained residual; no 20-AA generator should be trained before that.
