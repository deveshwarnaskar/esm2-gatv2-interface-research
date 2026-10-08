# V9 mechanism frontier update — 2026-10-08

**Status: architecture search continues. Novelty claim: NONE. Original final holdout: SEALED. PR #5/#6 and all negative checkpoints remain untouched.**

This checkpoint incorporates the completed V9 nuisance-projection stress test plus fresh exact-mechanism literature checks. It narrows the next search before any additional model fit.

## Current durable evidence

1. **V5 physical alternate-pose route:** failed `0/270` eligible poses across `0/9` independent families. Do not reopen or relax.
2. **V6 paired measured-data route:** failed the protected-family gate; the AbDist fallback completed under its frozen protocol and its primary rank result was negative.
3. **V7 public interaction-sign route:** demonstrated substantial family-separated same-mutation/different-partner signal in IntAct, but the separately frozen experimental paired-structure gate failed.
4. **V8 relational target-switch operator:** the joint swapped-pair scorer failed its frozen development comparison against the independent partner scorer; confirmation remained sealed. Independent audit also found prior operator-level precedent for generic swapped-pair antisymmetric comparison functions.
5. **V9 hard quality-orthogonal projection:** failed as a benign mechanism stress test. Across 60 measured PDZ positions, `29/60 = 48.33%` had squared target-contrast/abundance overlap at least `0.25`, mean retained target-contrast energy after projection was `0.6592`, and the top amino-acid alternative was preserved at only `61.67%` of positions. Hard deletion of a measured quality direction therefore has a material signal-erasure risk on this source.

## Fresh exact-mechanism collisions

### MoCHI is a direct collision with the obvious measured-mediator successor

Faure & Lehner, *Genome Biology* 2024, DOI `10.1186/s13059-024-03444-y`, already fits custom mechanistic genotype-to-phenotype graphs with latent biophysical traits, nonlinear phenotype maps, assay observation maps, and multimodal measurements. For KRAS it jointly models abundance plus binding to six partners, with a shared folding/stability trait and partner-specific binding traits. For PDZ/GB1-style systems it explicitly separates folding and binding free-energy effects through thermodynamic observation models.

Therefore the next architecture cannot be called novel merely because it replaces hard subtraction by a model of the form

`quality = f_Q(mutation)`

`binding_target = h_target(quality, direct_interaction_target)`.

That broad mediator/nonlinear-observation structure is already occupied.

### DETANGO occupies PLM stability/function deconvolution

Ding et al. 2026, DOI `10.64898/2026.02.03.703560`, explicitly deconvolves PLM mutation effects into stability-related and function-related components using computational or experimental stability information, including experimental abundance in its DMS setting. It extends the analysis across homologous families and functional contexts.

Therefore `PLM mutation effect - stability/quality component = function component`, whether implemented by projection or learned disentanglement, is not a defensible novelty claim.

### Joint condition-shift inference is established

Bloom-lab work on jointly modeling deep mutational scans already estimates a shared mutation effect plus regularized experiment/condition-specific shifts and is designed specifically to identify mutations whose effects change across homologs or conditions. A shared-plus-context-shift statistical decomposition is therefore not new on its own.

### Cross-context generation is increasingly occupied

- **Odin-Multi (2026):** one shared binder sequence optimized simultaneously across on-target and off-target complexes.
- **Chamaileon (ICML 2026):** cross-context binder modeling and mixed sampling for one sequence across multiple interaction contexts.
- **ProteinGuide (Nature Biotechnology 2026):** experimental-property guidance of pretrained sequence generators including ProteinMPNN.
- **AgForce / AAMFM (2026):** antigen-conditioned categorical sequence generation with mechanisms explicitly intended to force antigen information into residue distributions.
- **DSSA-PPI (2026):** ESM-2 plus structure-aware residue modeling, 20-AA residue preferences and mutation ranking with experimental optimization.
- **PPIFormer / MIPPI / PLM-interact / ReCLIP:** partner- or complex-conditioned mutation-effect modeling occupies the broad target-specific mutation head.

### Multi-property and uncertainty steering are also occupied

Recent protein sequence-design methods already use Pareto or constrained multi-property optimization, uncertainty-weighted steering, and property-guided sequence generation. These cannot be added as a cosmetic second objective and claimed as the architecture contribution.

## Candidate paths explicitly rejected at this checkpoint

The following are **not** promoted as the next novel architecture candidate:

1. **Hard orthogonal/Fisher projection of quality** — V9 shows material signal-erasure risk; orthogonal projection is also generic prior art.
2. **Soft or nonlinear quality mediator alone** — MoCHI and DETANGO occupy the broad mechanism.
3. **Independent target score difference or shared+target residual** — already occupied by multi-condition DMS models, partner-specific mutation predictors, multistate design and the project's own V8 factorized control.
4. **Joint swapped-pair scorer** — V8 failed and the generic operator has explicit prior art.
5. **Cross-context set encoder / one-sequence-many-target optimizer** — Chamaileon and Odin-Multi occupy the broad capability.
6. **ProteinMPNN prior + assay/property steering or KL-regularized guidance** — ProteinGuide, BA-DDG, SimBinder-IF and related work occupy the broad recipe.
7. **Generic cross-attention/GAT target injection** — already crowded by target-aware inverse folding and antigen-conditioned sequence models.
8. **Codon-aware extension** — separately audited and not justified by the current protein-level labels; codon optimization itself is active prior art.

## Important new data clarification

The final 2026 PDZ homolog dataset (*Seven complete comparative maps of allosteric mutations in a protein family*, Nature Communications 2026, DOI `10.1038/s41467-026-71005-x`) provides 21,802 inferred free-energy changes: 9,064 folding effects over five homologous PDZ domains and 12,738 binding effects over seven interactions. Processed data and code are public.

This is high-value mechanistic evidence, but it does **not** solve the project's family-generalization requirement: the five proteins are homologous PDZ domains and form one broad family. MoCHI is also the inference framework used to derive the folding/binding energetic traits, so these inferred energies are not an independent validation of a new deconvolution architecture.

## Remaining architecture frontier

After the above eliminations, the project should no longer search by recombining familiar blocks (`ESM2 + graph + residual + quality head + multi-target loss`). A surviving candidate must introduce a **nontrivial operator or learning constraint with a scientifically necessary consequence** that cannot be reduced to the closest methods.

Three ideas remain worth exact auditing before implementation, not yet promoted:

### A. Amino-acid-simplex transport trust region

Instead of adding unrestricted target logits, define target conditioning as a constrained transport of the binder-only categorical distribution over the 20 amino acids. The target may move probability mass only through a learned/chemically defined transport geometry and within a fixed transport budget. This is different from a free additive residual only if the transport constraints genuinely restrict the function class and yield a testable inductive bias.

**Collision risk:** optimal transport, Wasserstein objectives, categorical flow matching and probability-simplex geometry already appear in protein ML/design. A fresh exact audit is mandatory; merely using the words `Wasserstein`, `Fisher-Rao` or `transport` is not novelty.

### B. Partially identified interaction distribution

Treat ordinal/sign-only interaction measurements as constraints on a set of compatible 20-AA distributions rather than pretending that binary increase/decrease labels calibrate absolute probabilities. The output would be a credal/set-valued residue preference object intersected with the binder-only prior, with a separate rule for selecting sequences only when the target-specific ordering is identified.

**Scientific attraction:** it directly respects the project's repeated finding that sign/contrast data do not identify probability scale.

**Collision risk:** partial identification, conformal/uncertainty sets, preference learning and robust protein optimization are established fields. It may be a statistical contribution rather than a new neural architecture. Exact prior-art audit required.

### C. Explicitly measured direct-effect design objective without hard nuisance deletion

Use measured quality as an observed covariate and ask only for the target-specific component that remains predictable after conditioning on it, without asserting that the representation itself is quality-free. This can support a cautious experimental endpoint even if it is not a new architecture.

**Collision verdict already strong:** MoCHI/DETANGO occupy most of the architectural idea. This route is currently better viewed as a validation/benchmark formulation than as the paper's architecture novelty.

## Decision

**No architecture is frozen for training yet.** The fastest defensible continuation is an exact operator-level audit of candidates A and B. Candidate C is already largely collided as architecture but remains useful for evaluation.

The next model fit should occur only if one of A/B survives with (i) a mathematical non-equivalence statement relative to unrestricted logit correction/guidance and (ii) an observable endpoint available on current measured data. Otherwise preserve the negative architecture-search conclusion and do not manufacture novelty by renaming a standard combination.
