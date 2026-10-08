# V12 registration-centered interface adapter audit — 2026-10-08

**Status: `ARCHITECTURE_COMPOSITION_SURVIVOR`; generic projection/operator novelty is REJECTED. No claim of first-ever/unique architecture. No biological model fit performed. Original final holdout remains SEALED. PR #5/#6 and every negative checkpoint remain untouched.**

V11 was rejected before training because its off-site commutator reduced exactly to an ordinary target-conditioned perturbation field. V12 therefore returns to the project-specific scientific variable that survived the earlier literature audits: the *registration* between target residue identity/features and interface geometry, while keeping both marginal information sources fixed.

## 1. Candidate architecture

For a binder design position `i`, let the target-interface neighborhood contain target hidden states

`T = {t_1, ..., t_m}`

and geometry slots

`G = {g_1, ..., g_m}`.

The observed complex supplies a particular registration

`R+ = {(t_1,g_1), ..., (t_m,g_m)}`.

Let `A_theta(T,G)` be a shared-weight target->binder interface adapter whose messages may depend jointly on target features and geometry. The V12 correction is

`C_theta(T,G) = A_theta(T,G) - E_{pi in Pi} A_theta(pi(T), G)`,

where `Pi` is a frozen matched permutation/null family that changes only which target feature is assigned to each geometry slot. Target-feature multiset, geometry multiset, binder sequence, binder backbone and model weights are identical in both paths.

The resulting block can be inserted as a zero-start residual inside frozen ESM-2, preserving the original native ESM-2 head. A binder-only structural prior can be used later, but ProteinMPNN is not part of the V12 novelty claim.

## 2. What V12 is trying to prevent

An unrestricted target-conditioned adapter can improve a residue score using:

- target identity alone;
- target sequence-composition shortcuts;
- geometry density alone;
- interface distance statistics alone;
- a constant target-specific bias;
- or the actual relationship between *which target residue feature occurs at which geometric slot*.

V12 hard-codes a matched-marginal null so that the first four classes of main effects cannot by themselves survive the V12 correction when they are unchanged across the permutation orbit. Only registration-sensitive target-feature x geometry interaction can survive the subtraction.

This is an architecture constraint, not a claim of a larger function class. An unrestricted network can represent the same final mapping; V12 restricts how target-dependent evidence is permitted to enter the residual path.

## 3. Exact additive cancellation

For a message of the form

`m(t,g) = c + f(t) + q(g)`,

permuting the `t` values changes neither the target-feature multiset nor geometry slots. Therefore

`sum_k m(t_k,g_k) = sum_k m(t_pi(k),g_k)`

for every permutation `pi`, and

`C_theta(T,G) = 0`.

This is the main architectural null. Target-only and geometry-only main effects are forced out of this residual branch rather than merely discouraged by a loss.

## 4. Bilinear boundary and first collapse check

For a bilinear interaction term

`m_int(t,g) = t^T B g`,

the exact all-permutation-centered V12 residual reduces to

`sum_k (t_k - mean(t))^T B (g_k - mean(g))`.

So the simplest V12 instance is a centered cross-covariance/bilinear interaction statistic. That mathematics is not new.

This matters because V12 must **not** claim novelty from bilinear fusion, covariance, tensor products, feature interactions or centering. Bilinear attention/pooling and cross-domain interaction maps are established across machine learning and biomolecular interaction prediction.

The role of the nonlinear shared adapter is therefore not to pretend the bilinear identity disappears; it lets the architecture isolate the non-permutation-invariant component of an arbitrary interface message function rather than fixing one bilinear interaction form.

## 5. Group-averaging / Reynolds-operator collision

Define the permutation averaging operator

`P_Pi A(T,G) = E_pi A(pi(T),G)`.

Then V12 is exactly

`C = (I - P_Pi) A`.

Group averaging/Reynolds operators are old and well-developed. Relational pooling and invariant/equivariant Reynolds networks explicitly average neural functions over permutation groups. More generally, `P` projects onto the group-invariant component and `I-P` extracts the complementary non-invariant component under the stated function-space geometry.

Relevant general prior art includes:

- Murphy et al. relational pooling / permutation group averaging;
- Sannai, Kawano & Kumagai, *Invariant and Equivariant Reynolds Networks*, JMLR 2024;
- broader frame/group averaging work for invariant/equivariant networks.

Therefore **the operator `(I-P)` is not novel**.

## 6. Functional-ANOVA / pure-interaction collision

V12's motivation of removing main effects and retaining a target-feature x geometry interaction also has generic statistical prior art. Functional ANOVA decompositions and interaction purification explicitly separate main effects from pure interactions. Lengerich et al., AISTATS 2020, show that interaction components require identifiability constraints and give an exact purification procedure.

Therefore V12 cannot claim to invent:

- main-effect removal;
- pure interactions;
- interaction centering;
- ANOVA decomposition;
- permutation averaging;
- cross-covariance interaction features.

## 7. Protein-design collision audit

The project already has strong prior art for each broad ingredient:

- LM-Design / proseLM / SPURS / PocketGen: structural adapters and structure-conditioned pLM design;
- MINT / PepMLM: interacting-partner or target-conditioned sequence representations/generation;
- ProteinMPNN / LigandMPNN / ESM-IF: geometry/environment-conditioned inverse folding;
- LOGICA: gated context adapters with native token heads plus contrastive logit-space learning and structured negatives;
- RedNet and other 2026 target-aware redesign methods: target-conditioned fixed-backbone design and contrastive selectivity;
- AlloGen and related multistate methods: differential scoring across structural states;
- ContrastQA / DProQ / ORIGAMI-style work: decoy/complex-quality discrimination and contrastive graph learning;
- PepMLM specificity analysis: matched vs shuffled target-binder pair controls;
- general protein graph work: shuffled/perturbed graph controls are long established.

The repository's older CIGAT architecture also already proposed *training/evaluating* correct geometry against matched plausible-wrong geometry. V12 is not allowed to relabel that old protocol as a new idea.

## 8. Exact boundary that remained after the bounded search

The inspected protein-design sources did **not** reveal an architecture that simultaneously does all of the following as its internal residue-design branch:

1. keeps the target-feature multiset fixed;
2. keeps the interface-geometry multiset/slots fixed;
3. changes only the feature-to-geometry registration through a matched permutation orbit;
4. runs the **same** target-to-binder adapter weights on actual and null registrations;
5. injects only the orbit-centered `(I-Pi)A` component into the sequence model;
6. retains an ordinary direct/base path separately rather than calling target conditioning itself new;
7. uses the resulting internal registration-sensitive component to alter categorical amino-acid predictions.

That is a narrower architecture *composition* than the generic ingredients above.

A bounded absence is not proof that no paper anywhere has this exact composition. It is only enough to avoid immediate rejection at this checkpoint.

## 9. Mathematical sanity check

`scripts/research_audit/verify_v12_registration_centered_adapter.py` uses an exact five-slot permutation orbit and a shared toy interface adapter containing target-only, geometry-only, constant and bilinear target x geometry terms.

Frozen seed `23` result:

- additive/main-effect residual norm: `9.7112788816e-15` (numerical zero);
- joint interaction residual norm: `4.1950482818`;
- bilinear closed-form cross-covariance error: `1.0764011587e-15`;
- mean residual over the full permutation orbit: `5.8603933256e-16`;
- changing only the target-feature/geometry registration changes the residual by norm `7.5390878740`;
- an unconstrained target-only head remains nonzero (`2.3291501261`), demonstrating that the V12 null is a genuine restriction rather than a property every target head already obeys.

All assertions pass. No ESM-2 training, ProteinMPNN training, biological labels or protected holdout were used.

## 10. Originality verdict split correctly

### Generic operator originality

**REJECTED.** Group averaging/Reynolds projection, functional-ANOVA interaction purification, bilinear/covariance interactions and permutation controls are established.

### Protein-sequence-design architecture composition

**SURVIVES THE CURRENT BOUNDED AUDIT.** No inspected protein design architecture was found that uses the specific matched-marginal registration orbit as an internal shared-weight residual constraint before amino-acid prediction.

### Empirical usefulness

**UNTESTED.** The mathematical null can be correct while the branch is useless, noisy or worse than a standard adapter.

### Global novelty / first-ever claim

**NOT ESTABLISHED.** Do not write `first`, `unique`, `proved novel` or equivalent language.

## 11. Why V12 is better motivated than V8-V11

V8 added a richer output-level relationship and lost to the simpler factorized scorer.

V9/V10 routes either collided with established machinery or lacked identifiable data support.

V11 looked operator-novel but collapsed symbolically into an ordinary perturbation field and was killed before training.

V12 has a different reason to exist: the architecture imposes a scientific null tied directly to the original project's geometry question. If target features and interface geometry contribute only through their separate marginals, the V12 branch must be zero. It can activate only when their registration matters to the shared interface adapter.

That property is verifiable independently of model accuracy.

## 12. Next gate

Do **not** run a large benchmark yet.

The next gate is a tiny implementation-equivalence test on the actual CIGAT adapter code:

- create actual and matched-registration-null graph views from the same target/binder example;
- share every adapter parameter across both views;
- verify exact cancellation for deliberately additive target-only + geometry-only message controls;
- verify nonzero response only when target-feature x geometry interaction is enabled;
- verify zero-start still exactly recovers the frozen ESM-2 baseline;
- compare the registration-centered branch with an ordinary one-pass GATv2 branch under the same parameter budget;
- do **not** use the original final holdout.

If the real code cannot preserve these null properties because of graph construction, attention normalization or mismatched neighborhoods, reject V12 or fix the mathematical definition before any training. If the properties hold, V12 becomes the first architecture in this search worth freezing for a small development experiment.

## 13. Existing CIGAT adapter compatibility gate

The abstract null was then checked against the repository's actual `CrossInterfaceAdapter`, not a new toy network. To preserve the exact target-feature multiset seen by each receiving binder residue, the null acts **within each binder residue's incoming interface-edge neighbourhood**: source hidden states are permuted across the fixed incoming geometry slots, while receiver identity, edge features and adapter parameters are unchanged.

`scripts/research_audit/verify_v12_existing_adapter_null.py` expands each observed interface edge to a source slot only for the null calculation. The observed path is exactly preserved: the expanded and original adapters agree to max absolute error `0.0` for both mean and GATv2 attention.

Frozen seed `37`, exact `3! x 3! = 36` registration orbit:

- mean-attention centered residual norm: `7.2593565902e-16` (numerical zero);
- GATv2 registration-centered residual norm: `0.1431388129` (nonzero);
- original-vs-expanded GATv2 max absolute error: `0.0`;
- zero-start centered residual norm: `8.3359194090e-16`;
- zero-start adapter output versus input binder max absolute error: `0.0`.

All frozen assertions pass. This matters because the candidate can be implemented using the existing tested interface adapter semantics rather than replacing CIGAT with an unrelated model. It also confirms the desired control boundary: a mean/additive message path cannot create V12 signal from registration shuffling, while the joint GATv2 score/value path can.

This still is **not** an empirical performance result. No sequence labels were scored and no development/validation/final-holdout examples were used.

## 14. Updated checkpoint decision

V12 has now passed two pre-training gates:

1. the pure mathematical matched-marginal cancellation gate; and
2. compatibility with the repository's existing CIGAT interface adapter and zero-start identity contract.

The generic group-centering operator is established prior art, so the project cannot claim a new mathematical operator. The surviving candidate claim is narrower: **a protein sequence-design architecture composition that injects only the registration-sensitive component of a shared target-to-binder interface adapter after marginal-preserving within-neighbourhood target-feature/geometry reassignment**.

That exact composition has not been found in the bounded protein-design audit so far. The next action is to freeze the production-form V12 block and a tiny development-only comparison; usefulness remains separate from originality and the original final holdout remains sealed.
