# Concurrent sign-reversal candidate: independent collision review — 2026-10-08

Status: CONDITIONAL DATA/ORDINAL-PREDICTOR HYPOTHESIS; NOVEL ARCHITECTURE UNPROVED; NO TRAINING AUTHORIZATION.

## Concurrent work read and preserved

The exact-interaction branch advanced from f3d956fd4b4b8ea69ef87e6ff42290245bc6f460 through 66b810437a3c310518f532f5528cdf9eea2556e7 to 435a8a8a6928059161bbdfd0613195f1210e96f9. Both added documents were inspected. No concurrent file was edited.

The IntAct audit reports 157 same-mutation/same-publication opposite-partner substitutions across 90 mutated proteins and 85 publications. These are parser outputs from the concurrent audit, not independently reproduced here and not 90 independent families. Its new frozen family gate requires 8 clean mutated-protein components, 12 clean partner components, reservable 3/4 confirmation components and 20 clean mutation/publication cases. Outcomes are pending. Preserve these thresholds and all prior negatives.

## Independently checked closer prior art

| Source | Evidence checked | Occupied mechanism | What this inspection does not establish |
| --- | --- | --- | --- |
| DSSA-PPI, DOI 10.1039/D5SC08898D | Publisher-indexed methods and official Agitw/DSSA-PPI@3a40a5cf157d1ced18082b6f09b0ea3dd20d0018, scripts/model/ppiformer.py blob 06718770ec0bacff27670aba5e5a01fb9efee989 | Complex geometry and ESM representations; 20-output residue classifier; softmax probabilities; WT-versus-mutant log odds used for binding-effect prediction | Frozen binder-only prior plus same-study cross-partner ordinal objective and both-side family tests |
| PLM-interact, DOI 10.1038/s41467-025-64512-w | Publisher full text, mutation methods; official code revision ab2ae6ae1aa81accf4c1f7f6f341164baf97809a noted | IntAct increase/decrease labels; WT/mutant/partner triplets; supervised log interaction-probability-ratio classification | A structure-conditioned residual generator or explicitly paired same-study sign-reversal training |
| SynFit, DOI 10.64898/2026.05.21.726972 | Official luo-group/SynFit README; revision 4a11c268b5719ea3c64459a5bb5b4f3a45f0b09a | Shared and property-specific sequence representations, multi-partner KRAS learning, Bradley–Terry ranking and a pretrained-prior anchor | The exact structural/sign-reversal/distribution contract or independent causal separation of protein quality |
| DGIF, DOI 10.1002/advs.75988 | Publisher full text and official source pin already committed | Auxiliary property guidance of a frozen inverse folder | Exact same-substitution partner-differential supervision |

Primary links:
- https://pubs.rsc.org/en/content/articlehtml/2026/sc/d5sc08898d
- https://github.com/Agitw/DSSA-PPI/blob/3a40a5cf157d1ced18082b6f09b0ea3dd20d0018/scripts/model/ppiformer.py
- https://www.nature.com/articles/s41467-025-64512-w
- https://github.com/luo-group/SynFit/tree/4a11c268b5719ea3c64459a5bb5b4f3a45f0b09a

The DSSA-PPI “disentangled” term concerns modality/attention contributions; do not equate it with experimentally validated quality-versus-interaction disentanglement. Likewise, shared/property-specific embeddings are not by themselves measured causal traits.

## Consequences for the new narrower proposal

The core remains fixed-backbone structural prior plus target-dependent categories. Adding same-study opposite-direction supervision narrows the estimand to an ordinal contrast; it does not automatically create a new architecture.

1. Target-independent P0 and q cancel from the paired mutation contrast. The new proposal therefore inherits the committed primary-endpoint limitation: contrast accuracy alone cannot evaluate their contributions to final sequence probabilities.
2. Across-panel centering inherits the reference-panel and empty-interface issues in PAIRED_OBJECTIVE_IDENTIFIABILITY_ADDENDUM_20261008.md.
3. Ordinal signs identify an ordering, not a calibrated 20-category design distribution. Multiplying all interaction logits by a positive constant preserves ordering but changes softmax probabilities. A pairwise logistic objective imposes a modeling scale; it does not measure that scale from qualitative labels. Logit magnitude may be driven by regularization on separable comparisons.
4. Sparse sign reversals do not supply every amino-acid transition at every position. Shared model extrapolation is a hypothesis, not direct 20-AA supervision.
5. A same-study sign reversal challenges a purely common additive mutation-effect explanation under consistent, monotonic assay-response assumptions. It does not exclude indirect interactions, different assay orientations, localization effects, context-specific quality coupling or curated annotation errors. Retain the source methods and ambiguity handling rather than claim complete quality separation.
6. Both binder and partner homology must remain excluded across splits; count split-feasible transitive components, not names, publications or rows. Existing protected-family failures remain frozen.

## Conservative verdict

REJECT generic structure + ESM + 20-AA logits + experimental mutation effects as novelty; DSSA-PPI/PPIFormer supplies a direct collision. REJECT generic IntAct partner-aware mutation direction as novelty; PLM-interact supplies a direct collision. REJECT generic shared/property-specific multi-assay learning or ordinal ranking as novelty.

The exact same-study sign-reversal-supervised residual distribution is still NOT VERIFIED AS ALREADY DONE, but absence of that verification is not evidence of novelty. Its current scientific status is a narrower, testable ordinal interaction hypothesis conditional on the frozen family and structure gates. Generative/calibration and quality-disentanglement claims remain insufficiently identifiable under ordinal labels alone.

Do not stop at rejection of the broad candidate: carry the already frozen IntAct eligibility screen to its outcome, preserve failure if it fails, and evaluate the remaining structural ordinal hypothesis against matched PLM-interact/eSIG-Net, scalar graph and DSSA-PPI-style category-head baselines if the gates pass. A strong empirical benchmark or residual generalization result can be useful even if the eventual architecture is a combination of established methods.

## Next highest-value action

Let the concurrent worker finish the frozen IntAct family screen without duplicated source downloads or gate changes. Integrate the explicit inference/scale/contact contract and endpoints on a separate reviewed checkpoint. If only ordinal labels survive, freeze an ordinal-predictor claim; add an independently measured quality/distribution endpoint before asserting a sequence-design mechanism.

No architecture fitting, predictions, sequence generation, protein engineering or original holdout read occurred in this review. PR #5/#6 and all concurrent source artifacts remain untouched.
