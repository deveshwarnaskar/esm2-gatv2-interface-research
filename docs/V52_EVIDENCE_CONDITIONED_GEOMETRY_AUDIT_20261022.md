# V52: evidence-conditioned contact-specific GATv2 intervention in ESM-2
Date: 2026-10-22. Branch: research/v52-evidence-conditioned-geometry-20261022.
Research status: **implemented and software/structural tested**; biological improvement **NOT shown**.

## Why existing ESM-2 + GATv2 is not finished

The original interface adapter inserts a target->binder GATv2 update after ESM-2 layer 3. It passed software tests, but Stage C on 292/58/58 (final holdout sealed) failed its preregistered improvement gate, and later native-pose vs reassigned-edge diagnostics on five old pilot validation complexes found essentially zero benefit. The existing 2026-10-22 internal V49 adapter does modify GATv2 attention, but also has a DIRECT score-memory -> ESM hidden-state path unrelated to target geometry. That can permit sequence-response memorization to masquerade as structure learning.

**Engineering decision:** Replace that shortcut in an isolated experimental successor. Preserve the original V49, graph and model modules, all branches, protected holdout, and all negative evidence.

## Closest external work studied

- SPURS (Nature Communications, 2025): lightweight adapter rewiring of ProteinMPNN geometry inside frozen ESM-2, with explicit measured mutation-effect objective and multi-mutant epistasis head. Substantially outperforms simple final-layer concatenation on its benchmarks; our algorithm must beat equally informed controls, not just demonstrate a functioning hook.
  https://www.nature.com/articles/s41467-025-67609-4
- LM-Design (ICML, 2023): structural surgery/adapter + iterative sequence refinement, not merely terminal ranking.
  https://proceedings.mlr.press/v202/zheng23a.html
- SurfDesign (KDD 2026): surface geometry / equivariant local information fused into PLM, tested for binder and enzyme design.
  https://arxiv.org/abs/2606.07567
- Fitness Translocation (Bioinformatics, June 2026): homolog mutation-effect transfer using ESM embedding offsets, with GFP and related-family evaluations.
  https://academic.oup.com/bioinformatics/article/42/7/btag415/8712836
- Existing V49 RA-SACT: conservative transfer from matched partner-specific experimental mutation landscapes with sparse E calibration. It cannot be assumed to work with only unrelated docking scores or an arbitrarily changed protein X.

No exact formulation novelty is asserted. Similar uncertainty gates, bilinear contact interactions, residual corrections and conditional encoders have extensive precedent.

## Architecture V52

**Old** direct bypass:

    h' = h + gate_geometry * GATv2(target contacts)
           + gate_response * projection(V49 mutation-response panel)

The direct response branch can affect residues with NO target contacts.

**V52 controlled intervention:**

    memory_i = Encode(per-residue response scores, available-score mask)
    reliability_i = source-only evidence quality, in [0,1]
    geometry_ji = RBF(CA distance) + backbone orientation features
    contact_ji = memory_i * tanh(target_key_j + edge_key_ji) * reliability_i

    G0_i = conventional GATv2 message on target contact graph
    G1_i = GATv2 message where contact_ji changes attention and edge values
    h'_i = h_i + tanh(gate_geom) * G0_i
                + tanh(gate_response) * reliability_i * (G1_i - G0_i)

- Difference between paired graph messages isolates evidence-specific *contact* intervention, with no feature shortcut around the graph.
- Single-neighbor receivers also respond because mutation evidence affects edge VALUES as well as attention weights.
- Zero reliability, missing response at a position, zero contact edges, or response gate off yields exact original GATv2 behavior. Both gates are initially zero so pretrained ESM-2 is unchanged at initialization.
- V49 response identities remain known-reference, binder-local and explicitly masked. Original masked-WT leakage guard in V49ConditionedInterfaceESM is inherited.
- The reliability scalar **is not automatically a calibrated probability**: the caller must derive it using source-only records and never outer heldout labels. Need a validated estimator before biological training.
- All source/mutation references must match exact assay endpoints and residue indices. Fake docking values cannot be silently passed as measured effects.

**Geometry V52** is more than 16 C-alpha distance RBFs: it encodes 3D target-local contact direction, 3D binder-local inverse direction and 3x3 relative orientation using right-handed backbone frames (N, C-alpha, C): 16+3+3+9 = **31 features per contact**. These remain rotation/translation invariant, but respond when backbone local orientation changes while all C-alpha coordinates are held fixed. Real C-alpha graphs omit these distinctions; this is a meaningful representation change though no longer an untested mathematical primitive.

This is still NOT SurfDesign's atomistic surface features and omits side-chain chemistry, electrostatics, uncertainty in predicted poses and explicit orientation-equivariant surface dynamics.

## Experiments ACTUALLY executed

### 1. Original V49/ESM/GATv2 integration verification

On earlier V51 branch, seven real software tests passed with official ESM-2 8M including internal hidden-state changes and nonzero gradients, plus a safe synthetic V49 score tensor. They show correct implementation, not better biological outcomes.

### 2. V52 isolated tests

- Nine V52 causal/guard checks pass under WSL Torch + fair-esm, including two actual pretrained ESM-2 8M forwards/backpropagations.
- Five oriented-geometry checks pass (N/CA/C frame validity, rotation/translation invariance, local orientation contrast with exact C-alpha invariance, empty edges, degenerate frames rejection).
- No contact => response cannot bypass GATv2.
- Zero evidence reliability => exactly old GATv2.
- One-neighbor contact => response still influences value and downstream ESM.
- Mutation memory and target/edge correspondence change internal attention/ESM logits.
- The pretrained backbone is frozen while response-gate gradient is nonzero.

### 3. Real historical complex coordinates, but synthetic response evidence

Ran scripts/v52_real_geometry_probe.py using the five original PINDER pilot **validation** complex structures, no train/test label selection or original sealed holdout access. Real N/CA/C coordinates and unmodified official ESM-2 8M checkpoint used. Matched original C-alpha contact topology counts: **32, 97, 47, 58, 74** (cutoff 8Å). New orientation features are 31-D; all edges are real geometry.

One shortest structural val example (2zae) was scored through the real 8M ESM-2 internal hook with deterministic **RANDOM SYNTHETIC evidence values**, not V49 or biological assay outputs. The new model's amino-acid logits differed from the native graph baseline (max absolute change **0.14156**, mean absolute change **0.00393**) when artificially setting nonzero gates; exact fallback held at zero confidence. **These changes prove causality only; they are not performance gains**.

### 4. Previously executed V51 empirical prerequisite

Published fluorescence experiments on avGFP and amacGFP supported 744 identical pseudo-aligned single-substitution effects across naturally ~18% divergent reference backgrounds; cross-homolog Spearman **0.4970**, descriptive site bootstrap **[0.4179,0.5740]**, permutation control near zero. Twelve-target-label ridge correction reduced average rank correlation to **0.3967**, guarded to **0.4277**. Thus injecting unqualified calibrated responses may hurt. No binding/structure counterpart exists for these GFP data.

## Limitations and next measurable GO gate

**Still NOT tested:** any benefit of the new internal module over ESM-2 + GATv2, V49 alone, sequence-only ESM-2, SPURS, simple late fusion, or direct docking on independently measured real binding changes. No 20-substitution improved variant or de novo binder produced. Geometry and mutation-response observations must be matched *within the same experimental construct and target partner*.

Need independently evaluated non-sensitive interaction assays with aligned reference/mutant identities, measured outcomes across related partners, real interface geometry, and heldout substantially changed backgrounds. Predeclare:
- ESM-2-alone; GATv2-only; V49-only where valid; V49-conditioned old adapter; new V52 geometry-evidence residual; equal-budget late fusion and strong published structural priors;
- native vs misregistered interface pose preserving confounders; shuffled response matrices; negative reliability; all individual ablations;
- primary family-disjoint measured-response Spearman and actual top-k experimental success; extra independent target/family confirmation.
- 3+ seeds; predeclared dev split; keep original final holdout sealed. Superiority demands measured out-of-family gain beyond all baselines, not a changed tensor.

For de novo, sequence candidates from a validated generator will require a measured-response-trained quality estimator and structure/complex consistency evaluation. V52 itself is a conditional **representation module**, not a generator or experimentally validated fitness function. Do not hallucinate E calibration. Without measured E anchors, frozen V49 must be replaced by an explicitly trained no-calibration student, separately evaluated.
