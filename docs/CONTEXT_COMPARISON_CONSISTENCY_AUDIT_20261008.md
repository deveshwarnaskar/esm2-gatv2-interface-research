# Joint context comparison: mathematical and evidence audit

Date: 2026-10-08. Status: audit completed; novelty unproved; no candidate fitting authorized by this document.

This is an additive review of the concurrent candidate, not a replacement of its protocol. Base audit snapshot: `9a7a9b4bd9e75b3cab9ce8ddd3f52c029c2dae2b` (PR #7). Concurrent exact branch was read at `d30d97ddf446e030b96177f56171cf731ec1967a`, then at `68d4ef775446abeafef87bb6273fa917edf3ea6b`. The latter adds the separate paired experimental structure gate. Preserve both histories, PR #5/#6, prior failures and sealed original holdout.

## Actual progress: first family gate now passes

The concurrent result at `743cd0b8ba73334a2d01497295b5cb0e433acfe6` supersedes the earlier pending family status. An independent read of its pinned `screen.json` and `summary.json` verifies their exact SHA256 digests, all unit-level taint flags against the saved accession screen, unique unit accounting, family membership partitions, reconstruction of the joint family graph, component-size histogram, summary arithmetic and reserve feasibility.

Verified aggregate counts: 526 candidate units, 167 clean units, 87 clean cases, 59 clean proteins in 57 components on the first side, and 151 partners in 124 components on the other. The joint graph has 41 connected components. An independent exact-count subset calculation confirms that a reserve satisfying the frozen minimums can be separated while retaining the required development/training counts. This checks feasibility, not a chosen final partition or statistical power.

Reproducer: `scripts/research_audit/verify_v7_family_aggregate.py`. Result: `results/evidence_identifiability_audit_20261008/v7_family_aggregate_validation.json`.

Run against the two original files from the pinned commit:

```
python scripts/research_audit/verify_v7_family_aggregate.py --source-directory /path/to/pinned/files --output /tmp/family_validation.json
```

This audit did not rerun alignments, certify distant homology absence, verify original annotations, or validate coordinates. The experimental structure gate at `68d4ef7` is a separate prerequisite. Its later result at `5fc706e2ab0214fe852a921a63dd95351693f951` fails, as independently checked below. Its frozen thresholds are unchanged. No model or original holdout scores were read.

## A consistent change field is a difference of ordinary fields

Fix all other inputs and use anonymous category logits. Let `d(x,y)` denote destination-context y minus source-context x. Remove the category-common softmax gauge by subtracting the category mean.

If exact additive path consistency holds for every triple,

`d(x,y) + d(y,z) = d(x,z)`,

then choose a fixed reference r and define `f(x)=d(r,x)`. Substituting `(r,x,y)` gives

`d(x,y)=f(y)-f(x)`.

Conversely every such difference satisfies identity, swap sign reversal and additive path consistency. The argument holds independently for each category and each fixed conditioning input. If identities hold only modulo a category-common constant, the same proof applies after gauge removal.

**Consequence:** joint inputs plus exact path consistency cannot establish a genuinely nonseparable output function. A joint parameterization may have a different inductive bias, budget or optimization behavior; those possible benefits need evidence against the difference comparator. This is a function-level result, not a statement that two finite networks have identical parameter efficiency or train identically.

If only identity and swap sign reversal are required, a joint comparison can contain cycle inconsistency. The executable counterexample passes those two invariants but has a nonzero three-context cycle sum. Such a field cannot equal differences of any absolute context field.

However, exact differences of a common, consistently defined measured quantity telescope. Therefore unexplained cycle inconsistency is not automatically a useful new mechanism. It may represent annotation disagreement, scale differences, missing conditioning inputs or estimation error. A genuinely comparison-dependent endpoint would be a different research question and requires a new explicit estimand.

## Sparse comparisons limit this check

On a graph with n context nodes, m edges and c connected components, the incidence rank is `n-c`, with `m-n+c` independent cycle constraints. For k categories after gauge removal, multiply those dimensions by `k-1`.

- A tree can fit every measured edge with a difference field. It supplies no cycle test of nonseparability.
- Disconnected components leave category-specific offsets between components unidentified.
- On an incomplete graph, triangle checks are insufficient. The anonymous four-cycle example has no triangles but has a nonzero global cycle sum. All independent cycles must be checked for a global difference representation.

These are standard comparison-graph facts, not a new architectural contribution. Qualitative directions do not supply calibrated edge magnitudes and cannot be inserted into a cardinal cycle-sum calculation as though they were common-scale measurements.

## Relative probabilities are distinct from destination probabilities

Suppose an absolute family of categorical distributions is

`p_x = softmax(log p_base + f(x))`.

For `d(x,y)=f(y)-f(x)`, updating the actual source distribution yields

`softmax(log p_x + d(x,y)) = p_y`.

In contrast, rebasing every change on the same base distribution yields

`p_relative(y versus x)=softmax(log p_base+d(x,y))`.

This is a reference-dependent relative distribution. It equals the absolute destination only when `f(x)` is category-common, or in other accidental degenerate cases. It should not be labeled `p_y` without an additional justified reference contract.

The deterministic anonymous example gives maximum probability disagreement 0.206368 between the base-rebased change and destination, while actual-source transport recovers the destination to 1.11e-16. Changing the reference changes relative probabilities by 0.303166. These numbers illustrate the algebra; they are not domain performance measurements.

Likewise, positive scaling preserves qualitative category comparisons while changing probabilities. The anonymous scale example changes probabilities by 0.780739. A direction-only objective cannot establish a calibrated generative distribution or independently measured quality separation. A scale selected by regularization is a modeling convention.

## Reproducer and validation

`scripts/research_audit/check_context_comparison_consistency.py` uses five anonymous categories and four context labels, with no sequences, structures, source observations, pretrained weights or training. Committed output: `results/evidence_identifiability_audit_20261008/context_comparison_consistency.json`.

```
python scripts/research_audit/check_context_comparison_consistency.py --output /tmp/context_comparison_consistency.json
```

Default seed 20261008 passed. Additional seeds 0, 7, 17 and 27 passed; the default output was reproduced identically. Checks cover potential recovery, gauge handling, antisymmetric nonpotential examples, the triangle-free global cycle, probability interpretation, qualitative scale ambiguity, and disconnected comparison support. This verifies the mathematical counterexamples, not the proposed domain model.

## Primary-source comparison and uploaded papers

- Jiang, Lim, Yao and Ye, *Statistical ranking and combinatorial Hodge theory*, arXiv:0811.1067v2: its author abstract describes decomposing pairwise comparisons into a difference/potential part and cyclic inconsistency. https://arxiv.org/abs/0811.1067 . This establishes broad comparison decomposition precedent; it is not an exact domain-model collision.
- Koppel et al., *Pairwise Learning to Rank by Neural Networks Revisited*, DirectRanker, conference author PDF, Sections 3 and Theorem 1: shared subnets, output differences and an odd sign-preserving output provide identity, swap sign reversal and ordering transitivity. Ordering transitivity is weaker than the additive path consistency proved above. https://ecmlpkdd-storage.s3.eu-central-1.amazonaws.com/former-websites/2019/downloads/paper/400.pdf . The full PDF was retrieved and its theorem inspected. Generic paired-network symmetry is occupied.
- Huang et al., *Generalization Analysis of Pairwise Learning for Ranking With Deep Neural Networks*, Neural Computation 35(6), DOI 10.1162/neco_a_01585: publisher-indexed abstract describes shared-weight paired networks inducing antisymmetry. Full publisher retrieval failed; use only that abstract-level claim. https://doi.org/10.1162/neco_a_01585 .
- Uploaded `2105.14491v3-2.pdf` is Brody, Alon and Yahav's GATv2 paper (ICLR 2022), not evidence that combining existing attention with the current objective is new. Its dynamic-attention result concerns query-dependent neighbor rankings, a different property from this comparison contract. SHA256 `641f2dd8af8901ebb39bbeca18cf8e0ee92f3e343996e8d1b0038e3ce5033285`.
- Uploaded `2022.07.20.500902v3.full.pdf` is Lin et al.'s ESM-2/ESMFold paper. Its masked-token modeling and 8M-to-15B model family support treating ESM-2 as an established component; it does not validate the current paired endpoint. SHA256 `dc19d7e35535a494fbe42af894395ecea1b0730cbc35264557e2c38b407720a3`.

The repository's closer MIPPI, PLM-interact, PPIFormer/DSSA-PPI, JUN, SynFit and other domain collisions remain in force. This audit does not claim that one published domain system contains every proposed condition, nor claim global absence of such a system.

## Verdict and next question

Reject identity, swap sign reversal, generic paired inputs, and path consistency as sufficient novelty claims. Reject treating a reference-dependent change distribution as a calibrated destination distribution. Retain joint-versus-difference parameterization only as an unproved empirical hypothesis, conditional on the existing data and structure gates.

The next narrower question is whether joint input processing improves held-out comparisons over a matched ordinary-score difference with the same inputs and supervision. Any gain would first establish an empirical result; it would not automatically prove a new output function, calibrated probabilities, or quality separation. Comparison graph coverage and source-specific measurement scales must be recorded before interpreting that result.

Highest-value remaining steps: preserve the failed experimental structure gate; settle the absolute-versus-relative output contract and measured endpoint; complete the exact implementation-level comparison; then use prospectively frozen matched controls only if a separately declared route meets eligibility. This audit changes no thresholds and does not silently implement or train a replacement architecture.

## Independently verified experimental structure upper-bound failure

During checkpoint verification, the concurrent exact branch advanced to `5fc706e2ab0214fe852a921a63dd95351693f951`. Its saved discovery artifact SHA256 is `a55407df869bd6d72125ea76b33c2f8659fcb4b5a88a36cca019aefe978e767b`.

`scripts/research_audit/verify_v7_structure_upper_bound.py` independently recomputes the unique pair pool from the already verified clean units, checks every saved entry count, reconstructs paired availability, matches the seven saved units, recomputes their distinct cases/families, and evaluates the frozen minima. Result: `results/evidence_identifiability_audit_20261008/v7_structure_upper_bound_validation.json`.

Verified: 162 unique pairs, 20 with any saved entry, only seven units with both contexts available, spanning six cases, four first-side families and eight partner-side families. The required minima are 20, eight and 12 respectively. All three optimistic upper bounds already fall short; downstream assembly, method, residue, interface or alignment filters can only remove units. Therefore this experimental-complex route cannot pass from the fixed pool. Reserve feasibility need not be evaluated to establish failure.

```
python scripts/research_audit/verify_v7_structure_upper_bound.py --source-directory /path/to/pinned/files --output /tmp/structure_validation.json
```

The directory must contain the two family files from `743cd0b` and the structure discovery file from `5fc706e`. This verification does not repeat discovery queries or claim current database completeness. It validates the pinned protocol outcome and the monotone upper-bound argument. Predicted coordinates cannot silently repair an experimental-source gate.

The independently verified family pass remains valid. A sequence-only comparison benchmark remains feasible in principle, with an explicitly ordinal claim and established partner-conditioned methods as controls. It cannot validate the rejected experimental-structure route or the final sequence distribution.

Before evaluating such a benchmark, audit outcome-dependent pair ordering: tuples identified as increasing-versus-decreasing are selected from labels. Supplying that order or annotation-role metadata at test time can make an always-positive comparator appear successful. Outcome-blind ordering, reciprocal checks, and removal of annotation-role inputs are prerequisites for an interpretable evaluation. That is an evaluation-contract requirement, not a new architecture or a completed experiment. A modeled-coordinate route requires its own prospective freeze and remains unapproved here.
