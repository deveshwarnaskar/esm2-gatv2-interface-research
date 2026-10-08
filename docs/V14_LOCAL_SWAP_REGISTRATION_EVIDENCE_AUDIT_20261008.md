# V14 local-swap registration evidence architecture audit — 2026-10-08

**Status: `PLAUSIBLE_SCALABLE_COMPOSITION_CANDIDATE`, not a novelty claim. No biological/model fit performed. Original final holdout remains SEALED. V12 and V13 negatives remain binding.**

## Why V14 exists

V12's hidden registration-centering branch survived mathematical and implementation gates but failed its frozen cheap empirical escalation rule. V13 moved the matched-registration comparison into amino-acid evidence space, but the exact full permutation normalizer reduces to a matrix permanent and is therefore not a practical general production operator.

V14 keeps the two scientifically useful constraints — exact marginal preservation and candidate-level evidence — while replacing the factorial full orbit with a canonical **local transposition orbit**. It is a new candidate, not a rescue or threshold change for V12/V13.

## Candidate architecture

For binder design position `i`, let the incoming target-interface neighbourhood contain `M` target states and `M` fixed geometry slots. For amino-acid candidate `a`, a shared pair scorer produces

`A_a[j,k] = s_theta(a, h_i, t_j, g_k)`.

The observed registration score is

`S0(a) = (1/M) sum_j A_a[j,j]`.

For every unordered pair of slots `j < k`, define the exact score after swapping only those two target-feature assignments:

`S_jk(a) = S0(a) + (A_a[j,k] + A_a[k,j] - A_a[j,j] - A_a[k,k]) / M`.

The local matched-null set contains the identity plus **all single transpositions**. Its size is

`K = 1 + M(M-1)/2`.

The V14 registration evidence is

`r_i(a) = S0(a) - logmeanexp({S0(a)} union {S_jk(a): j<k})`.

The final categorical distribution may be formed as

`p_i(a | B,T) proportional to P0_i(a | B) exp(alpha r_i(a))`,

where `P0` is a separately retained binder-only prior. `P0`, softmax/exponential tilting, contrastive energies and log-sum-exp are established machinery and are not the candidate novelty.

## Why this is computationally different from V13

V13's full one-to-one permutation partition contains `M!` registrations and is a matrix-permanent partition function. V14 uses the complete one-swap neighbourhood of the observed assignment. Once the `M x M x 20` pair-score tensor is available, every transposition score is obtained from four pair entries. The null therefore requires `O(20 M^2)` pair values and `O(20 M^2)` swap-delta arithmetic rather than factorial/exponential assignment enumeration.

No negative is sampled and no arbitrary subset of swaps is chosen: all transpositions are included.

## Exact architectural nulls

### Additive main-effect null

If the pair score separates as

`A_a[j,k] = c_a + f_a(t_j) + q_a(g_k)`,

then every swap has exactly the same total score as the observed registration, so every `S_jk(a)=S0(a)` and `r_i(a)=0`.

Thus target-feature-only, geometry-only and candidate-specific constant effects cannot enter through the V14 registration branch.

### Common-shift invariance

Adding the same candidate-specific scalar to every registration score leaves `r_i(a)` unchanged.

### Exact marginal preservation

Every V14 counterfactual is a permutation of the same incoming target-feature multiset over the same geometry slots. Unlike an independent-with-replacement null, it preserves multiplicities exactly in every counterfactual.

### Joint relabeling invariance

Jointly relabeling the target-feature indices and geometry-slot indices only relabels the set of transpositions. The evidence is unchanged.

### One-edge null

For `M < 2` there is no registration degree of freedom and the architecture defines `r_i(a)=0`.

## Important limitation: local, not global registration evidence

V14 does **not** equal the full permutation likelihood ratio. A three-cycle can change the assignment score even when every single transposition leaves the observed score unchanged. The verifier includes an explicit cycle witness.

Therefore the allowed scientific interpretation is narrow:

> V14 measures whether the observed target-feature/geometry assignment is favored relative to every one-swap matched counterfactual.

It must not be described as proving global registration optimality or integrating the full permutation orbit.

This limitation is intentional and buys exact polynomial computation without silently approximating the V13 permanent.

## Bounded prior-art collision audit before fitting

The search was deliberately scoped to operator-level and protein-design collisions.

### Already occupied and excluded from the claim

- noise-contrastive estimation, InfoNCE, log-likelihood ratios, local negative sets and log-sum-exp energy normalization are generic prior art;
- energy-based protein design and target-conditioned sequence priors are established;
- structural inverse folding already predicts categorical amino-acid distributions from geometry;
- antigen-aware inverse folding and multistate/specificity design already condition sequence decisions on interaction partners;
- graph contrastive learning and shuffled-feature controls already use corrupted structural/context views;
- docking/complex-quality models already contrast native-like and decoy interface configurations;
- DGI-style shared encoders on original versus shuffled graph features are prior art;
- the repository's own earlier CIGAT work already used correct-versus-wrong geometry as an experimental/control idea.

V14 therefore cannot claim novelty from "contrastive learning", "swapping", "negative sampling", "target conditioning", "geometry-aware design" or "energy correction".

### Closest newly inspected protein-design/search results

The bounded search inspected current antigen-aware inverse folding, IgDesign2-style shuffled decoding order, protein/ligand contrastive decoys, learned protein potentials, and interface decoy scoring. These occupy broad sequence/structure conditioning and decoy comparison, but no inspected method used the exact internal composition below.

### Narrow composition that survives this bounded audit

No inspected protein sequence-design architecture was found that simultaneously:

1. constructs a candidate-amino-acid score matrix crossing the *same* incoming target-feature multiset with the *same* geometry-slot multiset;
2. uses the observed assignment plus the complete set of one-swap target-feature/geometry reassignments as the inference-time matched null;
3. shares every scorer parameter across observed and counterfactual assignments;
4. converts that local assignment contrast into a per-amino-acid log-evidence correction;
5. combines only that correction with a separately retained binder-only prior.

This is a bounded absence, not global novelty proof.

## Fast pre-implementation gate

`scripts/research_audit/verify_v14_local_swap_evidence.py` must pass before production code. It checks:

- exact fast swap-delta equality to explicit swapped assignments;
- additive target/geometry main-effect annihilation;
- candidate-specific common-shift invariance;
- joint relabeling invariance;
- normalized positive final 20-AA distribution;
- polynomial null size;
- a cycle-only counterexample proving the local-vs-global interpretation boundary.

If any invariant fails, V14 is rejected before implementation.

## Current claim boundary

V14 is a **plausibly distinct, scalable protein-sequence-design composition relative to the mechanisms inspected so far**. Generic mathematics and all broad capabilities are prior art. Historical first-ever status and empirical usefulness remain unproved.

If the algebraic gate passes, the next step is production wiring with zero-start identity and software tests, followed by one separately frozen tiny development screen. The protected final holdout remains sealed.
