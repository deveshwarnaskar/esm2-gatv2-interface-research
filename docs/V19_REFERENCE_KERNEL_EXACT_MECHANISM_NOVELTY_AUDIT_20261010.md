# V19 reference-conditioned kernel — exact-mechanism novelty/collision audit — 2026-10-10

**Status: CONSERVATIVE PRIOR-ART AUDIT. Novelty claim: NONE.**

This audit was refreshed after freezing and running the independent SH3 weight-tied confirmation. The experimental decision is already **FAIL**, so this document must not be used to promote V19 even if no paper below is an exact line-for-line implementation.

## Exact conjunction audited

The narrow mechanism was not "ESM-2 + GATv2", target-aware inverse folding, mutation-effect prediction, assay guidance, or multi-target design. Those broad ideas are occupied.

The exact conjunction searched was:

**A. Frozen inverse-folding prior** — a fixed structural prior `P0_i(a|B)`, intended to be official ProteinMPNN.

**B. Target-conditioned ordered mutation field** — a learned `q_i(w->a|B,T)` whose score depends on the current/reference amino acid `w`, candidate amino acid `a`, binder context, and target.

**C. Reference-residue-conditioned mutation supervision** — measured cross-target mutation effects train the same `w->a` object rather than a detached classifier.

**D. Normalized 20-AA refinement distribution used directly for generation** — `K_i(a|w,B,T)=softmax(log P0_i(a|B)+q_i(w->a|B,T))` is itself the candidate sequence distribution.

**E. Experimental cross-target supervision through that same kernel** — experimental mutation measurements across interaction partners supervise the refinement that is used for generation.

A prior method need not use the symbol `q` or `K` to collide. Functional equivalence matters more than notation.

## Bottom-line verdict

I did **not** verify a published system that cleanly instantiates all A+B+C+D+E in exactly the same factorization. That is only an **absence of a verified exact collision in this bounded audit**, not proof of historical priority.

More importantly, the proposed contribution is squeezed by several very close precedents:

- ProteinGuide already combines pretrained sequence generators including ProteinMPNN with experimental/property predictors to alter the sampling distribution directly without retraining the base generator.
- StaB-ddG initializes from ProteinMPNN and then uses experimental folding and binding measurements to learn mutation-dependent binding energetics.
- BA-DDG explicitly transfers inverse-folding log likelihood into supervised and unsupervised PPI mutation-effect prediction through a thermodynamic/Boltzmann formulation.
- eSIG-Net explicitly models WT-versus-mutant sequence differences in the context of a specific interaction partner and learns interaction perturbations.
- RedNet performs target-side-chain-aware fixed-backbone binder redesign and contrastive decoding for on/off-target selectivity.
- Odin-Multi jointly optimizes one shared 20-AA binder sequence/logit tensor across multiple target/off-target contexts and can regularize it with ProteinMPNN/LigandMPNN losses.
- Shanker et al. use complex-conditioned inverse-folding likelihoods to guide experimentally validated antibody/protein evolution without task-specific training.
- Bendel et al. already supply the dense JUN cross-partner mutation landscape and global-versus-partner-specific thermodynamic decomposition that motivated earlier V19 supervision.

Thus even before the SH3 result, any defensible claim would have had to be about the *full joint factorization and demonstrated advantage*, not any ingredient or pair of ingredients. The independent confirmation now fails that advantage test.

## Collision table

Legend: **Y** = substantially occupied; **P** = partial/related; **N** = not verified in that work. This is a mechanism-level comparison, not a patent claim.

| Prior work | A frozen/pretrained IF prior | B target-conditioned refinement | C WT/reference-conditioned mutation learning | D normalized/direct AA generation | E experimental mutation/property supervision | Collision with V19 and remaining mismatch |
|---|---:|---:|---:|---:|---:|---|
| ProteinMPNN (Dauparas et al., *Science* 2022) | Y | P | N | Y | N | Occupies the structural 20-AA sequence prior and direct fixed-backbone generation. It does not supply V19's assay-trained partner-specific ordered mutation refinement. |
| ProteinGuide (Xiong et al., *Nature Biotechnology* 2026, DOI `10.1038/s41587-026-03207-z`) | **Y** | P/Y | P | **Y** | **Y** | Very close at the generator-guidance level: pretrained generators including ProteinMPNN are conditioned during sampling by one or more property predictors via Bayes-rule guidance; experiments include ProteinMPNN guided by experimental stability data and multiproperty on/off-target guidance. Predictor remains separate from the base generator and is not the same ordered `w->a` cross-target kernel. |
| StaB-ddG (Deng et al., ICML 2025, arXiv `2507.05502`) | P | **Y** (complex context) | **Y** | N | **Y** | Starts from ProteinMPNN/inverse-folding sequence likelihood, then fine-tunes on experimental folding stability and SKEMPI binding data to predict mutation-induced binding ΔΔG. Very strong collision with "inverse-folding prior + measured mutation binding supervision", but it fine-tunes an energy predictor and does not define V19's frozen-P0 additive normalized generator. |
| BA-DDG / Boltzmann Alignment (Jiao et al., ICLR 2025) | P/Y | **Y** (complex/unbound states) | **Y** | N | **Y** | Uses inverse-folding log likelihood, including ProteinMPNN implementations, in a thermodynamic cycle for mutation effects and supervised SKEMPI alignment. It is a scalar ΔΔG/energy construction rather than a target-conditioned 20-AA refinement generator. |
| eSIG-Net (Pan et al., *Nature Methods* 2026, DOI `10.1038/s41592-026-03086-x`) | N | **Y** | **Y** | N | **Y** | Explicitly represents WT-mutant differences and the specific interaction partner, then predicts mutation-driven PPI perturbation. Strong collision with B+C+E, but it is a discriminator/interaction-effect model rather than an inverse-folding generator. |
| RedNet contrastive decoding (Xie & Xu, bioRxiv 2026, DOI `10.64898/2026.05.09.722041`) | P | **Y** | P | **Y** | N/P | Target side-chain-aware binder redesign plus contrastive decoding for affinity/stability and on/off-target selectivity. Occupies target-aware direct redesign and contrastive target specificity, but not experimental cross-target mutation training through V19's same kernel. |
| Odin-Multi (Brasas et al., bioRxiv 2026, DOI `10.64898/2026.09.08.749745`) | P | **Y** | N/P | **Y** | N | A single shared binder logit/sequence tensor is optimized against several on/off-target complexes; ProteinMPNN/LigandMPNN sequence-distribution losses can regularize it. Very close to target-dependent direct 20-AA generation, but supervision is AF2/structural objective based rather than cross-target mutation measurements. |
| Shanker et al. complex ESM-IF (*Science* 2024, DOI `10.1126/science.adk8946`) | **Y** | **Y** | P | **Y** | N | Structure-informed inverse folding is extended to protein complexes and used to rank/generate experimentally improved antibody variants. It is unsupervised with respect to task-specific assay outcomes rather than trained through cross-target mutation measurements. |
| Bendel et al. JUN (*Nature Communications* 2024, DOI `10.1038/s41467-024-53195-4`) | N | **Y** | **Y** | N | **Y** | Dense amino-acid substitutions in JUN across the bZIP interaction network with thermodynamic separation of shared/global and partner-specific effects. Occupies the cross-target mutation estimand, not inverse-folding generation. |
| ProDualNet (2025, DOI `10.1093/bib/bbaf391`) | N/P | **Y** | N/P | **Y** | N | Structure-based dual-target sequence design with 20-AA outputs and optional ESM-2 features. Occupies broad dual-target target-aware inverse folding, but not experimental ordered mutation-field supervision. |
| ProteinGuide + ProteinMPNN specifically | **Y** | P/Y | P | **Y** | **Y** | This is the most important design-level collision: experimental predictor information can already modify ProteinMPNN sampling directly. V19's only remaining distinction would have been the exact ordered reference-conditioned field trained through its own normalized kernel and cross-target mutation geometry. |

## Code-level checks

The literature search was supplemented with current public code, not paper titles alone.

### ProteinGuide

Repository: `junhaobearxiong/proteinguide`, inspected at GitHub commit `93a962c03aff0c73f31e63cf82b4574e24750023` from current indexed code.

The README states that ProteinGuide conditions pretrained generative models on user-specified properties **without retraining the generative model**, modulating sampling with one or more predictive models via Bayes' rule. This materially occupies the generic claim "frozen generator prior + auxiliary experimental/property model + changed direct sampling distribution".

### StaB-ddG

Repository: `LDeng0205/StaB-ddG`, current indexed README at commit `b19a5d72637a6b581b16f38af39383658e5ae1a5`.

The released checkpoint lineage is explicitly:

- `proteinmpnn.pt` — ProteinMPNN initialization
- `stability_finetuned.pt` — after folding-stability fine-tuning
- `stabddg.pt` — final model fine-tuned on both stability and binding data.

The README says training first fine-tunes on the Megascale folding-stability dataset and then on SKEMPI. This is a strong collision with any broad claim that combining ProteinMPNN-like inverse folding and experimental binding mutation data is new.

### BA-DDG

Repository: `aim-uofa/BA-DDG`, indexed source `training/ddg_predictor.py` at commit `dd677025c0fd504c69e094118633ea2a88359067`.

The implementation constructs ProteinMPNN and includes a thermodynamic-cycle calculation over WT/mutant complex and isolated-chain energies. The ICLR paper explicitly connects inverse-folding log likelihood to mutation-induced binding ΔΔG and reports supervised as well as unsupervised SKEMPI results.

### Odin-Multi

Repository: `DigBioLab/odin_multi`, inspected indexed source at commit `e4567e487d43a4de36524f491e51ad1ea9730d1e`.

The code imports ProteinMPNN backpropagation/scoring helpers and manages target/off-target loss weights. The paper describes a shared binder sequence tensor in 20-AA logit/probability space jointly updated by multiple target contexts, with optional ProteinMPNN/LigandMPNN sequence-structure regularization.

## What is definitely not novel

Do not claim any of the following as a contribution:

- ProteinMPNN or inverse folding as a structural prior.
- 20-amino-acid normalized sequence distributions.
- target/antigen-aware inverse folding.
- direct sequence redesign conditioned on an interaction target.
- on-target/off-target or multi-target sequence optimization.
- WT-versus-mutant or ordered mutation-effect modeling.
- experimental binding/stability data used to train or guide an inverse-folding-derived predictor.
- a separate property predictor guiding a pretrained generator.
- partner-specific mutation-effect prediction.
- decomposing shared/global mutation effects from interaction-specific effects.
- contrastive decoding for binder specificity.
- ESM-2 features, graph attention, GATv2, or RFdiffusion upstream backbone generation.

## What remained syntactically distinctive before the SH3 result

The only narrow boundary not matched exactly in this bounded search was the simultaneous use of:

1. a **frozen** binder structural prior `P0`,
2. an additive target-conditioned ordered transition field `q(w->a)`,
3. explicit reference-residue conditioning,
4. normalization of `log P0+q` into the **same 20-AA kernel used for generation**, and
5. experimental cross-target mutation supervision entering **through that same kernel rather than a detached predictor**.

That exact factorization may still be uncommon. But uncommon notation/factorization is not a scientific contribution by itself. It needed to demonstrate an identifiable target-conditioned improvement over the frozen prior and matched controls.

The SH3 confirmation did the relevant falsification and failed:

- `K-P0 = -0.025749`, bootstrap 95% CI `[-0.042094,-0.009415]`.
- `K-K_meanT = -0.010817`, bootstrap 95% CI `[-0.017797,-0.003739]`.
- K beat P0 on only 2/8 held-out targets.

Therefore the exact factorization should **not** be promoted as the project's novel architecture, irrespective of whether a line-for-line literature duplicate exists.

## Search scope and limitations

Fresh searches on 2026-10-10 covered combinations of:

- inverse folding + mutation + experimental binding/ΔΔG
- ProteinMPNN + assay/property guidance
- target-conditioned / antigen-aware sequence design
- reference/WT-conditioned mutation prediction
- multi-target and on/off-target binder redesign
- direct sequence-distribution/logit optimization
- ProteinMPNN + SKEMPI
- arXiv, bioRxiv, medRxiv, publisher pages, supplements/code availability, and GitHub repositories.

Primary/current sources and code were preferred where available. No exact medRxiv collision was found in the bounded search; this is unsurprising because the closest work is computational protein engineering rather than clinical preprint literature. bioRxiv contains multiple very close target-aware redesign methods, including RedNet and Odin-Multi.

This search cannot rule out differently worded papers, unpublished systems, patents, private code, or future work. **Absence of an exact hit is not evidence of first-ever priority.**

## Final novelty decision

**Do not claim V19 as a novel validated architecture.**

The appropriate record is:

> We investigated a reference-conditioned normalized refinement kernel that combines a frozen structural sequence prior with a target-aware ordered amino-acid transition field trained from cross-target mutation measurements. A bounded exact-mechanism audit did not verify an identical full factorization, but close prior work occupies nearly every component and several larger functional combinations. More importantly, the preregistered independent SH3 weight-tied confirmation failed: the learned target-conditioned refinement did not improve the frozen ProteinMPNN prior and underperformed a target-mean ablation. We therefore reject this exact candidate rather than claiming architectural novelty.

The next architecture search, if continued, must start from a genuinely different falsifiable mechanism rather than retuning this failed V19 gate.
