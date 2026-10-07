# Exact interaction-mechanism audit — 2026-10-08

**Status:** current V6 IQDI/target-differential candidate is **REJECTED FOR TRAINING/PROMOTION UNDER V6**. **Novelty claim: NONE.** PR #5, PR #6, all negative results, the exposed historical validation split, and the original final holdout remain untouched.

## Repository evidence consumed

This checkpoint starts from the completed frozen AbDist fallback at `3b12442c56f4cf0dc5817a7e6e569963d546f652` and preserves the prior V6 source/family and collision-gate results:

- V5 physical wrong-pose gate: 0/270 eligible poses, 0/9 independent families; do not relax or reopen.
- V6 measured paired-data protected-family gate: 24/24 mapped candidates tainted, 0 clean family components, 0 clean paired components; predeclared minimum was five.
- AB-Bind: 51 exact same-antibody mutations across two target contexts but only three systems; diagnostic only, no broad family-generalized training evidence.
- Anthropic V3: no clean <=3-AA fixed-backbone shared-root mutation supervision under the frozen audit.
- AbDesign: 658 selected single-mutant rows are descriptive/overlap-tainted rather than independent confirmation.
- Frozen AbDist fallback: equal-PDB mean Spearman `-0.0728912083`, 95% antigen-cluster bootstrap `[-0.2370554009, 0.0835279469]`; negative primary result, preserved.

## Fresh exact-mechanism literature verification

The audit searched the **joint capability**, not names/acronyms. Fresh external verification strengthens the existing collision matrix:

### eSIG-Net (Nature Methods 2026)

Pan et al., DOI `10.1038/s41592-026-03086-x`.

- Predicts mutation-driven **interaction-specific** PPI changes from protein sequences.
- Explicitly focuses on WT-vs-mutant effects with a specified interaction partner and generalization across biological contexts.
- Therefore `partner-specific mutation-effect prediction`, including the same mutation having different consequences across partners, is not a defensible novelty claim.
- It is not itself a fixed-backbone normalized 20-AA inverse-folder.

### MutPred-PPI (RECOMB/bioRxiv 2026)

Stewart et al., DOI `10.64898/2025.12.20.695738`.

- Uses AlphaFold3-derived complex contact graphs plus protein-language-model node embeddings and graph attention.
- Predicts whether a missense variant disrupts a **specific** PPI and reports evaluation on previously unseen proteins.
- Therefore `PLM + graph attention + complex structure for interaction-specific mutation effects` is occupied.
- It is a perturbation predictor, not a 20-AA fixed-backbone sequence generator.

### ProteinGuide (Nature Biotechnology 2026)

Xiong et al., DOI `10.1038/s41587-026-03207-z`.

- Guides pretrained sequence generators, including ProteinMPNN, with experimental property predictors without retraining the generator.
- Demonstrates multi-property guidance and on/off-target-type tradeoffs.
- Therefore `experimental-property-guided ProteinMPNN generation`, `base model + learned property guidance`, and broad assay-guided sequence probability shifting are occupied.

### Existing repository collisions still apply

ProteinMPNN/LigandMPNN, Hsu antigen-aware inverse-folding analysis, Janusz et al. antigen-aware measured-mutant benchmark, SimBinder-IF, Refold, AgForce, ConTact, RedNet, Odin-Multi, ADAPT 2017, AlphaBind, Proteina-Complexa, ALLM-Ab, de Kanter quality/interaction decomposition and related methods already occupy the broad ingredients.

## Exact verdict on the current candidate

The following claims are **rejected** as novelty:

- target-conditioned inverse folding;
- normalized 20-AA per-position output;
- ProteinMPNN prior plus learned target correction/residual;
- ESM/PLM + graph-attention interface modeling;
- target-specific mutation-effect prediction;
- quality/stability versus interaction decomposition;
- target-vs-reference/off-target differential scoring;
- assay-guided ProteinMPNN/PLM generation;
- multistate/on-target/off-target sequence guidance.

The narrowest surviving intersection remains conceptually:

1. fixed binder backbone and fixed design mask;
2. binder-only structural prior `P0(a|B)`;
3. target-structure-conditioned per-AA residual `u_i(a;T,G)`;
4. explicit separation of target-independent quality from target-dependent interaction effect;
5. direct supervision/evaluation from repeated measurements of the **same substitution across target contexts**;
6. normalized 20-AA sequence-design probabilities rather than only a scalar mutation score;
7. prospective both-binder-and-target family separation.

A fresh search did **not verify one published system that jointly satisfies every item above**. This is **not evidence of novelty**. Under the frozen V6 data gate there are zero clean paired family components, so the mechanism is not scientifically testable at the required family-generalized level in V6. Consequently it must not be frozen as the project's novel architecture or trained merely because no exact paper title was found.

**Decision: V6 current candidate = NO-GO / insufficiently testable.** Preserve it as a well-defined negative feasibility result.

## Next narrower route: panel-factorized interaction residual

The highest-value next route is a newly versioned data gate around repeated mutation x target-panel measurements, with SEPIA as the strongest currently identified source candidate.

SEPIA (Altieri, Harman et al., bioRxiv 2026, DOI `10.64898/2026.04.17.719295`) reports:

- 180 Round-2 parent VHHs;
- 11,425 total VHHs including approximately 50–100 single-point mutants per parent;
- 19,982 synthetic epitope proteins (SEPs);
- >26 million PPI measurements;
- 36,803 mutant hit interactions involving 3,855 mutant VHHs and 1,435 SEPs;
- affinity-sensitive residues can differ between SEPs engaging the same VHH.

This data geometry could in principle identify a panel-factorized interaction term rather than raw affinity:

`y(v,t) = mu + Q(v) + C(t) + I(v,t) + epsilon`

where `Q(v)` is target-independent variant quality/main effect, `C(t)` is target main effect, and `I(v,t)` is the target-specific interaction residual. The decomposition is standard and is **not** itself a novelty claim.

However, the raw SEPIA matrix has **not been verified by this project as openly downloadable under usable terms**. Public web evidence currently points to SEPIA Round 2 being listed through Harell Data, and A-Alpha Bio publicly invites parties to contact them for datasets. Therefore the project must not pretend that >26 million measurements are already available locally.

## New source gate before model work

Before implementing/training a successor, a new score-blind `V7` source gate must verify:

1. actual access to raw pairwise measurements, not only aggregate paper numbers;
2. exact mutant identity and parent-VHH mapping;
3. target/SEP identities and pseudo-structure provenance;
4. assay censoring, replicate/QC and expression/quality fields;
5. usable research/license terms;
6. both-chain/domain overlap against all protected historical anchors;
7. independent parent-VHH and SEP structural/family components;
8. prospective train/development/confirmation split before model scores.

Only if this gate yields enough independent clean parent/target families should a new architecture be frozen. Otherwise preserve another NO-GO and search the next data source rather than weaken thresholds.

## Architecture-decision progress after this checkpoint

- Repository reconstruction / protected-history verification: **complete**.
- Frozen AbDist fallback: **complete, negative**.
- V6 measured paired-data eligibility: **complete, failed**.
- Broad and exact collision audit for the V6 candidate: **substantially complete; enough to reject V6 training/promotion**.
- Proven globally novel architecture: **not established**.
- Next candidate/source decision: **SEPIA/V7 data access and independence gate is now the highest-value unresolved item**.

## Immediate action

Do not spend compute training IQDI on the tainted V6 antibody panels. Verify SEPIA raw-data accessibility and terms first. If accessible, freeze a V7 family/assay protocol before inspecting model performance; if inaccessible, record the blocker and move immediately to the next repeated mutation x target-context source.
