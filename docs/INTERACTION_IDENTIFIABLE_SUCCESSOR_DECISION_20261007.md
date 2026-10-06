# Interaction-identifiable successor decision — 2026-10-07

**Status:** exact-mechanism audit and formal *conditional* architecture. No novel model, binding superiority, or training result is claimed. PR #5/#6 negative evidence and all frozen original holdouts remain untouched.

## New evidence that changes the decision

- The independent binder V5 source/family screen produced ten clean records across nine binder-specific family components, but its frozen LightDock competing-pose protocol yielded **0/270 eligible poses in 0/9 families**. The physical pose gate, not a model baseline, failed. The Actions run failed before docking; subsequent local execution preserved all nine audits. See `docs/EXTERNAL_BINDER_POSE_GATE_V5_DECISION_20261007.md` on `research/independent-binder-baselines-20261006` (head `78c165a`). Do not call G0/no contact a physically plausible G−.
- [Janusz et al. 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC13140557/) directly benchmarked antigen-aware inverse folding on experimental HER2, PD1, and AbDesign antibody mutant outcomes; its AbDesign set has 14 complexes, seven antigens, approximately 658 measured single mutations. The authors find limited use of antigen in their tested methods and emphasize that sequence recovery/confidence do not establish binding. This is an especially close **empirical precedent**. Inspect exact split, masks, complex input, ELISA ratios and baseline code before claiming any improvement.
- [de Kanter et al. 2026](https://www.biorxiv.org/content/10.64898/2026.03.24.713863v1) measured single and double mutations in *both* partners across four VHH–antigen complexes, using control binders to separate protein-quality effects from interaction effects. Its reported existing models mainly track quality. **This explicitly collides with generic binder/target mutational decomposition and quality correction.** Verify availability, permissions, raw labels, folds and target identities before using it; four complexes cannot independently establish broad family generalization.
- [AbAgym](https://github.com/3BioCompBio/Abagym) curates a preprint reporting roughly 335,000 mutations across 67 DMS datasets, but its current [repository README](https://github.com/3BioCompBio/Abagym) reports **68 datasets, ~324,000 nonredundant mutations and 36,541 nonredundant interface mutations**; pin the exact repository revision before counting. Its `DMS_score` is assay dependent and **not a direct measured binding-affinity change**. The dataset is noncommercial-use-only. Datasets, assay labels and family duplication must be inspected; 68 DMS datasets are not 68 independent systems.
- [Anthropic's measured miniprotein release](https://huggingface.co/datasets/Anthropic/claude-protein-binder-design) has 1,440 designs, two vendor readouts, and 1,320 assayed designs over 15 interpretable targets. Its per-design predicted backbone and pose can change alongside sequence, so global hit/nonhit classification cannot identify a fixed-backbone per-residue sequence effect. The source's final 354 binder calls were Claude adjudicated from traces and rubric; prioritize predeclared raw two-vendor consensus and separate disagreement/quality tiers. Vendor formats, target constructs, expression and avidity differ. No mature GDF-8 endpoint.

## Capability to test, with a narrower estimand

The old APUIF candidate `P1=softmax(log P0+u)`, assay head and optional pose ensemble is **not distinctive** as architecture: ProteinMPNN multistate, Refold correction, AgForce/ConTact gates, Hsu complex-vs-alone affinity test, SimBinder-IF assay training, and de Kanter quality separation cover broad ingredients. V5 removes the necessary physical wrong-pose training/evaluation cohort. Retire the *pose-anchored* architectural claim for now.

A scientifically identifiable target is the interaction-specific sequence decision, measured on the same binder backbone and assay:
```
q_i(a,t) = [y(s_i=a,t)-y(s_i=wt,t)]
           - [y(s_i=a,t_ref)-y(s_i=wt,t_ref)]
```
where `t_ref` is an experimentally assayed target allele or matched off-target and `y` is a properly normalized, quality-controlled binding measurement. The double difference cancels binder-variant baseline and target-allele main effects in the corresponding two-way comparison. It is a conventional interaction/epistasis estimand, **not a new mathematical invention**. Measurement censoring and changing target fold or assay format can still confound it. Protein quality should be measured with a control binder or expression/stability assay where available, not inferred perfectly from a P0 distribution. This is a potential *capability gap* only if exact prior methods cannot already design per-position 20-AA distributions that improve this measured interaction decision on unseen binder/target families.

## Formal conditional architecture: IQDI (interaction-and-quality-disentangled inverse folding)

This specifies an experiment, **not an assertion of novelty**. No expensive training until the eligibility and second collision gates pass.

**Input/output.** Target AA sequence and experimentally derived or provenance-labeled model structure for each measured target allele; candidate binder N/CA/C/O backbone positioned in a nominated complex; binder context and fixed/design position mask; optional experimentally measured quality covariates. Output normalized 20-AA probabilities at each design position and sequences sampled with fixed positions copied. Report separate per-AA binder-fold preference, target-dependent interaction correction, and uncertainty. No scalar pose classifier as primary output.

**Foundation.** Frozen official binder-only ProteinMPNN `P0_i(a|B,context)`; official full-complex ProteinMPNN, LigandMPNN where compatible, ESM-IF/AntiFold or AbMPNN for antibodies, and simple difference/fusion as matched baselines. Keep ESM-2 8M only as a measured sequence embedding ablation. Target allele and complex structures must be validated; do not substitute coordinates of wild-type side chains for a mutated allele without an explicitly labeled approximation.

**Representation/fusion.** Local atom-aware target–binder interaction neighborhoods with invariant distance, binder local-frame direction and chemical/charge descriptors, atom and uncertainty masks, and target allele identity. Exclude designable binder AA identity from geometry features. An interchain block emits `u_i(a;t,G)` and a quality/fold branch stays binder-only. Center `u_i` per position; `P(a_i|t,G)=softmax(log P0_i(a)+u_i(a;t,G))`. A two-way differential head computes `[u_i(a;t)-u_i(wt;t)]-[u_i(a;t_ref)-u_i(wt;t_ref)]`. A target-independent nuisance head fits observed expression/fold-quality effects only where assays permit; it must not claim measured intrinsic affinity absent a control. All of these architectural ingredients individually have precedent.

**Objectives.** First establish frozen baselines on identical positions and input information. If eligible measured matrices exist, fit a censored within-assay likelihood or pairwise rank on binding differences and the double difference; account for replicate and quality covariates. Add native sequence NLL and P0-relative KL only as fold-preserving regularizers. Use paired target swap / allele controls, binder-only target-blind ablation, interface atom-removal, target sequence-only ablation, and a noncontact target mutation control. Alternative poses are *diagnostics only* under a separately frozen physical gate. Balance training families and avoid leaking target/backbone across development. Never use original validation/final holdout for model selection.

**Inference/decision.** For a fixed binder backbone, fixed residues, target allele and optional reference target, return 20-AA probabilities and a differential candidate priority. Generate equal numbers at equal budgets from every baseline. Evaluate prospective family/target held-out assay mutation effect and top-k enrichment with family-cluster bootstrap confidence intervals and target-wise effects; calibration, expression, fold plausibility, NLL, and binding outcome are separate metrics. If a qualified measured two-way matrix across sufficient independent families is unavailable, this architecture remains a proposal and the deliverable is a rigorous benchmark/negative result.

## Second collision verdict on this precise candidate

- Structural residue-logit correction, interaction cross-attention, learned reliability, sequence KL, multistate difference, affinity supervised inverse folding, and quality disentanglement each **collide** with specific existing methods.
- The two-way binder×target interaction contrast is standard double-mutant-cycle reasoning and is measured in de Kanter et al.; it **cannot be claimed new**.
- The narrow joint capability, namely quality-controlled *20-AA target-allele-specific binder design probabilities on fixed backbones with measured differential interaction generalizing to prospectively unseen families*, is **not established by this audit as absent** from all prior art. It remains an explicit testable hypothesis. Run a focused full-text/code audit against de Kanter, antigen-aware inverse-folding benchmark, AbAgym, Hsu, SimBinder-IF, Odin-Multi, RedNet, AgForce, ConTact and affinity DMS models before training. If an exact implementation exists, reject this candidate.
- **Novelty claim: NONE.** The failure of V5 also means we cannot attach a pose-robustness novelty claim.

## Immediate data gate and order

1. Pin source versions and schema/assay provenance for de Kanter, AbAgym, AbDesign and Anthropic tables. Before viewing case-level outcome or model scores, freeze measured-only, expression/QC, variant alignment, PDB mapping, target construct, excluded historical anchors, both-chain/domain family grouping and target-wise split. Search for at least five independent families with actual binder-variant × target-allele paired measurements; unknown until audited. Count paired matrices, not raw mutant rows.
2. Reproduce official binder-only and full-complex baseline scores on the **same** assay positions and variants. Compare against a quality-only model and sequence-only target effect. Preserve no-go results. The reported paper baselines are context, not matched results in this project.
3. Only if paired measured coverage and exact-mechanism noncollision survive, freeze IQDI implementation/config/ablation and train ESM-2 8M-scale mechanics. Original final holdout remains sealed; historical validation remains outside selection.
4. If no eligible paired matrix, downscope to an independently validated measured single-target mutation benchmark and report target-conditioning limits without asserting the joint new capability.

## Decision log

- **Facts:** V5 0/270 eligible poses; exact prior binding and quality studies above; Anthropic two-vendor assay with backbone/pose confounding.
- **Failure:** no eligible physical wrong-pose cohort; no verified multi-family two-way binding matrix or matched assay baseline yet.
- **Hypothesis:** explicit controlled interaction residual may improve unseen-family differential sequence decisions.
- **Novelty:** unproven. No architecture promotion or success claim.
