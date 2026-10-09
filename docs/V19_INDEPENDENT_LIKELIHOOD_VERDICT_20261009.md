# V19 independent mechanism and prior-work verdict

**Status: conditional research proposal; historical novelty UNPROVED; empirical benefit UNTESTED. Generic shared-likelihood classification/training is prior art. No successor is cleared as a novel and successful architecture.**

Source: `research/v19-specificity-coupled-likelihood-20261009` at `72d5b747c14ad76b5b797d7de6b82df5e715f74a`. The inspected V19 additions are its specification, numerical verifier and sanity result. They do not include a new production module or trained performance result. Preserve the concurrent branch, V18's negative result and PR #5/#6.

## Independent mathematical result

Write `ell_T = sum_i log P_i(A_i | B,T)` and `b = sum_i log P0_i(A_i | B)`. The proposed retrieval score is `R_T=ell_T-b`. For the same observation, reference and positions across contexts,

`softmax_T(R_T) = softmax_T(ell_T)`.

This identity includes equality of gradients through the context-selection loss: a common reference subtraction cancels even when it depends on shared trainable parameters. It does NOT mean that P0 has no effect inside the normalized conditional P, or that training the conditional model is pointless. It means the explicit ratio subtraction contributes no additional context-choice operator.

With a uniform context prior and a coherent conditional likelihood, this is ordinary generative classification by Bayes' rule. Nonuniform context priors would add log prior weights. A restricted alternative panel defines a posterior on that panel; its probabilities are not calibrated physical interaction probabilities across all possible contexts.

If the sequence objective is the negative log likelihood at the positive context and the retrieval objective has weight lambda, their sum is

`-(1+lambda) ell_positive + lambda logsumexp_T(ell_T)`.

This is a shared generative/discriminative likelihood objective. No extra classifier is needed, but absence of an extra classifier does not establish a new architecture.

The source's six sanity assertions reproduce exactly. A separate 135-case anonymous audit checks ratio cancellation, scalar gauge invariance and the classifier gradient. Maximum cancellation error is `4.44e-16`; maximum gradient error is `5.79e-10`. Repeating the new audit yields byte-identical output.

## Concrete primary predecessor

McCallum, Pal, Druck and Wang, AAAI 2006, *Multi-Conditional Learning: Generative/Discriminative Training for Clustering and Classification*, Equation 2 explicitly combines weighted P(y|x) and P(x|y) likelihoods derived from one joint model. The 2007 follow-up explicitly uses the same parameter matrices for both components. This establishes generic tied generative/discriminative training priority, not an identical complete protein implementation. Different joint parameterizations or class priors need not give identical finite networks.

Primary sources:

- https://www.cs.umass.edu/~mccallum/papers/mcl-aaai06.pdf , page 2, Equations 2 and 8.
- https://maroo.cs.umass.edu/getpdf.php?id=763 , Sections 2.1 and 3.1.

The new domain-specific lead *Redesign selective protein binders using contrastive decoding* is available in the author's dissertation https://arxiv.org/html/2605.11189v1 , Chapter 4. Its contrastive scoring/decoding is related; a same-training-tensor priority claim has not been verified from that source in this audit. The bioRxiv full-page open returned an error. Do not claim an exact domain collision from its title alone or treat that retrieval error as absence of prior work.

## Limits of the claimed anti-shortcut guarantee

Scalar context biases cancel, but context-dependent category preferences do not. An anonymous two-category witness uses distributions `[0.9,0.1]` and `[0.1,0.9]`; selection probability for a correlated context code is 0.9 with no geometry or physical mechanism. Tying classification to generation ensures that the distributions differ; it does not ensure they differ for the intended physical reason. Matched nuisance controls and legitimate alternatives remain necessary.

The exact sequence-likelihood claim also needs a decoder contract. A fixed-context product of categorical distributions is normalized. Coherent autoregression is also normalized. A product of observation-dependent full-conditionals is generally pseudo-likelihood instead: the saved binary counterexample sums to 1.12 over its four observations and its incompatible cross-odds ratios are 16 and 2.25. This boundary does not invalidate the stated fixed-context factorization. It prevents silently replacing it with masked-ESM pseudo-likelihood while retaining an exact-joint claim.

Context-dependent reference baselines or different position sets invalidate common-baseline cancellation and create an additional scoring term. Freeze common positions, observation conditioning, reference semantics, context prior and alternative-panel semantics before any fit.

## Empirical and causal status

V18's failure is independently verified. It does not identify why the branch failed: a native reconstruction shortcut is a plausible interpretation, not a measured causal diagnosis. One epoch and small learned gates also do not establish impossibility of the entire mechanism family. A different training objective alone cannot establish that the suspected failure mechanism was corrected.

The source's proposed legitimate-alternative data gate is still unresolved. Do not label arbitrary mismatches as experimentally measured negative interactions. The PDZ source provides two homologous domains within ONE PDZ family; its two domains do not establish two independent families. Original protected data remain sealed.

## Decision and recovery

Retain V19 as an unvalidated training/application hypothesis, with the generic objective novelty claim rejected. Exact complete-system originality remains unresolved. The energy network's specific operator/feature-sharing rule is not supplied by the shared-likelihood identity, so this is not yet a cleared architecture novelty specification.

Before production fitting, require a defensible alternative-context panel and a specified mechanism difference beyond likelihood normalization, reference subtraction and tied learning. If the paper's claimed contribution is instead a new evaluation/learning setup, state that accurately and test it as such. Do not invent a new version number, tune V18 after its negative result, or promise a discovery on a deadline.

This audit used anonymous numbers and read-only evidence only. No domain fit, new sequence/pose outputs, or protected-data access occurred. Reproduce with `python3 scripts/research_audit/audit_tied_likelihood_classifier.py --output /tmp/v19-checks.json`; saved aggregate output is under `results/v19_independent_audit_20261009/`.
