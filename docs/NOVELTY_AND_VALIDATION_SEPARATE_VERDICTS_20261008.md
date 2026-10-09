# Architecture originality and empirical validation are separate decisions

Date: 2026-10-08. Status: no established novel architecture. This document separates originality, mathematical distinctness, testability and empirical benefit. It is not a new architecture implementation or authorization for another fit.

## Correction to the explanation of research gates

A benchmark cannot establish that nobody previously proposed an architecture. Literature, official implementations, and a precise account of what differs support originality. Mathematical analysis can show whether a proposed operator is merely an equivalent reformulation, or has a different function class or inductive bias. Neither is a universal proof of historical absence.

Experiments answer different questions: does the implementation work, does the purported mechanism affect the measured outcome, does it add value beyond appropriate controls, and does the result transfer under the stated evaluation? Dataset eligibility asks whether those claims can be tested at all. These gates should not be described as proof of originality.

A method can be original and perform poorly; an established method can perform well. An empirically successful application of existing operators can be a contribution, but should not automatically be called a new architecture. Conversely, a nontrivial new composition can merit a method contribution even when its parts are known; the audit must explain that composition rather than dismiss it solely by listing familiar components.

| Decision | Evidence needed | What it cannot establish |
| --- | --- | --- |
| Originality relative to identified prior art | Exact mechanism comparison, full text/code, explicit difference | Universal absence from all prior work |
| Mathematical distinctness | Derivation, equivalence or expressivity analysis under stated assumptions | Empirical benefit or historical originality |
| Testability | Appropriate measured endpoint, source provenance, adequate independent units | New architecture or successful model |
| Empirical benefit | Frozen controlled comparison and suitable uncertainty/confirmation | Historical originality |
| Calibrated probabilities or separated quality effects | An endpoint that identifies those quantities and checks assumptions | Validation from ordinal signs alone |

## Latest authoritative state

PR #7 audit head at recovery: `79687c79172ad9b89deb73c9c324159f8530ca7c`. Concurrent exact branch now contains a completed V8 result at `9615868f085030676e6c64ae84f885971c1f4b67`.

The family pass and experimental-complex failure remain unchanged. V8 is a sequence-only comparison diagnostic, not a fixed-backbone structure-conditioned categorical generator. The original final holdout and PR #5/#6 are preserved; V8 confirmation was not scored.

## New exact operator-level prior-art collision

The tested joint scorer uses the construction `g(c,x,y)-g(c,y,x)` for shared context c. Chau, Gonzalez and Sejdinovic's *Learning Inconsistent Preferences with Gaussian Processes*, AISTATS 2022, Section 3.1, explicitly discusses joint pair mappings transformed by subtracting the swapped mapping. It compares ordinary utility differences with richer skew-symmetric comparison functions, and gives approximation results for the latter. This occupies both the generic swapped-pair operator and the claim that comparisons need not reduce to scalar item scores. Source: https://proceedings.mlr.press/v151/lun-chau22a.html ; full paper https://proceedings.mlr.press/v151/lun-chau22a/lun-chau22a.pdf , printed page 4, Section 3.1.

This is an operator-level collision, not proof that the paper implemented the same neural network or domain-specific supervision. Its account of earlier 2010/2012 work is an earlier-priority lead, not an independently inspected primary implementation here. The 2022 source suffices to reject a claim that the generic operator was first introduced by this project.

DirectRanker also supplies an established shared-score difference architecture with identity and swap symmetry. Its ordering transitivity should not be confused with exact additive path consistency. Source: https://ecmlpkdd-storage.s3.eu-central-1.amazonaws.com/former-websites/2019/downloads/paper/400.pdf , Section 3, Theorem 1 and Equation 2.

The already committed proof adds a separate mathematical limitation: exact additive path consistency makes the category-centered change field a difference of ordinary fields. Without that condition, nonpotential skew comparisons are possible, but the general class is already prior art. The existence of a counterexample outside the difference class is mathematical distinctness from that restricted baseline, not historical novelty.

Earlier MIPPI, PLM-interact, PPIFormer/DSSA-PPI, multistate guidance and shared/property-specific modeling collisions remain in force at their previously documented scopes. An exact identical acronym, particular hidden width, chosen foundation model, or different application does not establish a new mechanism. The entire proposed conditional system has not been proved globally present or absent; no final architecture claim survives merely from that uncertainty.

## Independent audit of the new V8 result

Reproducer: `scripts/research_audit/audit_v8_novelty_validation_separation.py`. Aggregate result: `results/evidence_identifiability_audit_20261008/v8_novelty_validation_audit.json`.

```
python scripts/research_audit/audit_v8_novelty_validation_separation.py --source-directory /path/to/pinned/v8/files --output /tmp/v8_audit.json
```

The two inputs are `evaluation.json` and `split_manifest.json` from `9615868`. Their exact hashes are checked. The audit recomputes each saved development component loss from saved probabilities, all three-seed macro means, the paired component differences, the 10,000-resample interval, selected-epoch accounting, and the no-cross-partition family metadata condition. No model fitting, new predictions, embedding extraction, or confirmation scoring is performed.

Verified seed-mean primary losses: blind control 0.695054; independent scorer 0.491960; joint scorer 0.522193. The joint-minus-independent difference is +0.0302329, interval [+0.0019595, +0.0670833]. Positive is worse. The frozen development gate therefore fails and the confirmation result is null.

This establishes failure of this implementation under the frozen development decision. It does not establish that every joint model is inferior, that the idea could never work elsewhere, or that an architecture is old. There are seven development connected components. Early stopping used the same development set, and the saved component bootstrap does not rerun model selection or account for that selection uncertainty. Describe it as the frozen development diagnostic, not independently confirmed generalized inferiority. Arm B is a locally implemented factorization control; it is not an official MIPPI or PLM-interact reproduction.

## Newly identified contract discrepancies

The split builder sets `orientation_uses_outcome=false`, but its SHA256 input contains named `increase_partner` and `decrease_partner` values. The literal claim of outcome-independent ordering is therefore incorrect. A metamorphic test exchanges only the outcome roles while leaving the unordered pair and case unchanged. Some presented orders change. The existing development order is reproduced from that role-keyed construction; a generic unordered-pair hashing control remains invariant under role exchange.

This does not demonstrate model-exploited leakage. The inspected feature builder uses context/partner features and a separate label; it does not pass annotation-role fields, row identifiers or the orientation hash to the model. Crypto-hash parity can behave as randomized orientation. Both label classes are present, so this is not the earlier always-increasing-first failure. Preserve the numerical result, disclose the narrower contract discrepancy, and do not claim the intended invariant passed.

A second specification discrepancy exists: the freeze calls for mutation position normalized by sequence length, while the runner uses bounded log absolute position because length is absent from the manifest. The runner contains a transparent comment, but the freeze has no corresponding amendment in its file history. The freeze was committed at `7a39d5a` (03:01:43 UTC); the runner at `dd013e9` (03:08:27 UTC). Therefore the phrase 'exact frozen representations' needs qualification. This audit does not infer that the discrepancy caused the result.

No completed experiment is rewritten, no primary metric is changed, and neither discrepancy authorizes opening confirmation or retroactively rescuing the candidate. A corrected future diagnostic would be a separately versioned study.

## Separate verdicts and next action

- Generic joint pair processing with swap antisymmetry: **originality claim rejected by an explicit prior operator**.
- Exactly path-consistent category changes: **difference-field equivalence established under the stated assumptions**.
- Exact full domain-specific conditional system: **historical absence not established; no final novel architecture frozen**.
- V8 development benefit: **failed under its predeclared primary metric**, with protocol/selection qualifications above.
- Fixed-backbone experimental structure coverage: **failed its separate frozen gate**.
- Calibrated category distribution and quality separation: **not validated by this ordinal diagnostic**.

The next architecture search should begin with a concrete, nontrivial difference from the closest methods and a mathematical account of that difference, before another expensive experiment. A candidate does not need benchmark success to be called plausibly original relative to inspected prior art. It does need suitable evidence to claim its intended benefit. If no defensible method difference can be articulated, do not train another renamed combination and call it architecture novelty.

This checkpoint completes the current operator originality verdict and independently checks the concurrent V8 evidence. It does not invent a successor or promise a unique method. A benchmark, dataset curation or negative-result paper is a separate possible contribution, not a substitute label for the architecture the user requested.
