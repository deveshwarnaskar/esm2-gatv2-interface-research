# Antibody inverse-folding research (V65–V74): current evidence and next experiment

**Updated:** 28 October 2026 · **Status:** promising exploratory method, **not** independently validated/publishable binder-design model.

> **Important separation of research tracks.** The repository's root README and V49 RA-SACT describe **another project**: assay-conditioned mutation-landscape transfer, with measured sibling-context inputs. **V65–V74 is a separate antibody sequence-recovery research track** using pretrained ProteinMPNN-CMLM and ESM-2 with trained adapters and GATv2-style antigen–binder graph messages. Do not blend these as if they were one validated system. Likewise, older PINDER Gate C experiments have separate datasets/protocols, and their negative results remain authoritative.

> **New to Python or GitHub?** Start with [Step 0: beginner GitHub/code navigation, file-by-file imports, and class/function reading order](BEGINNER_CODE_WALKTHROUGH_V65_V74.md) before exploring the experiments.

## Quick route for a professor or reviewer

1. This file: purpose, frozen results, and limits.
2. [V74 complete validation-only component comparison](../results/v74_20261028/V74_FULL_COMPONENT_ACCURACY_REPORT.md) and [machine-readable matrix](../results/v74_20261028/component_comparison_matrix.json).
3. [V72 locked disagreement-graph validation](../results/v72_20261028/V72_VALIDATION_FINDINGS.md), with its [frozen protocol](V72_FROZEN_PROTOCOL_20261028.md).
4. [V73 fourth-fold frozen replication](../results/v73_20261028/V73_OUTCOME.md) and [all 935 internal cross-fitted predictions summary](../results/v73_20261028/V73_FOURFOLD_CROSSFIT_ROBUSTNESS.md).
5. [V70 failed direct/reversed graph experiments](../results/v70_20261028/V70_OUTCOME.md), [V69 failed signed correction](../results/v69_20261028/V69_OUTCOME.md), and [V68 repaired graph geometry but failed accuracy gate](../results/v68_20261028/trained_local_frame/V68_OUTCOME.md).
6. [V65 matched four-seed starting comparison](../results/v65_20261027/replication/REPLICATION_OUTCOME.md), [V66 no-neighbor repair](../results/v66_20261027/V66_OUTCOME.md), [V67 FIT-only graph-information audit](../results/v67_20261028/V67_FINDINGS_AND_COMPONENT_ACCOUNTING.md).
7. Review actual source and checkpoints per version in `scripts/v65*–v74*`, `notebooks/v65*–v73*` and `results/v65_20261027/–results/v74_20261028/`; notebooks and full raw data are **not** part of a single consolidated production pipeline.

## Exact problem and model inputs

Task: **retrospective native amino-acid sequence recovery** for a VHH/single-domain antibody **given its experimentally resolved antibody–antigen complex backbone** and known antigen sequence. The binder native amino acids are hidden from model input and used only for scoring. Primary endpoint is **macro per-complex recovery at binder residues contacting antigen within a 10 Å Cα distance criterion**; secondary metric is full-binder sequence recovery.

Frozen source models: pretrained ProteinMPNN-CMLM structural encoder/decoder, and ESM-2 8M (t6). FIT-trained smaller structural projections/correction heads and, in graph-equipped arms, custom directed bipartite **GATv2-style** graph attention. The original pretrained foundation weights were not fine-tuned. This graph is **not identical to standard PyG GATv2Conv**.

Best current *inference rule* uses four separately FIT-trained model instances:
- `B11,B23` = 20-class logits from two **no-extra-graph** trained models.
- `G11,G23` = matching logits from two **GATv2 equipped** models.
- `B = (B11+B23)/2`, `G = (G11+G23)/2`.
- For each binder position, `mask=1` only if `argmax(B11) != argmax(B23)`.
- Final = `B + 0.25 * mask * (G - B)`.

The 25% weighting and disagreement mask were selected during **V71 development**, then frozen in **V72** and used unchanged in **V73**. They are a simple selective **ensemble**, not a newly learned attention gate. A GATv2-only model remains weaker than no-graph.

## Performance, exact scope

### Original 128-complex development VALIDATION (previously consulted repeatedly)

| Same-panel comparison | Interface AAR | Full AAR |
|:--|--:|--:|
| Pretrained ProteinMPNN-CMLM alone | 47.714% | 53.675% |
| Frozen CMLM + frozen ESM-2 fixed 50/50 log-score fusion | 46.942% | 53.769% |
| V65 no-graph FIT-trained correction, average of seeds 11/23/37/51 | 59.515% | 80.802% |
| V65 direct GATv2, four-seed mean | 57.080% | 79.654% |
| V66 repaired direct GATv2, four-seed mean | 57.270% | 79.563% |
| V68 rotation-consistent direct GATv2, four-seed mean | 57.039% | 79.577% |
| V69 signed gated correction, four-seed mean | 59.498% | 80.751% |
| V72 **two-seed no-graph ensemble** | 59.447% | 80.956% |
| V72 **four-seed no-graph ensemble** | 59.518% | 81.018% |
| V72 **locked disagreement-gated GATv2 ensemble** | **59.862%** | **81.159%** |

V72 interface benefit: **+0.415 percentage points versus matching two-seed no-graph ensemble** and **+0.345 pp versus four-seed no-graph ensemble**. The family-bootstrap confidence intervals for **interface** benefit **cross zero**. This validation set was revisited during model development; it is **not a never-touched confirmatory test**.

The V74 additional ESM-2-only all-masked experiment scored 3.355% interface, but **ESM-2 received only binder length and all-mask tokens**, no backbone or antigen; this is an intentionally weak context-free diagnostic, **not** a fair comparative inverse-folding benchmark. An ESM-2 scorer conditioned on CMLM guesses scored 12.661%; its guesses come from ProteinMPNN-CMLM, and this is not standalone ESM-2.

### Original FIT-derived internal family-held-out panels (train models without evaluation families)

| Fold | Evaluated structures | Number of groups | No-graph two-seed ensemble | Same-model disagreement-gated graph | Paired gain |
|:--|--:|--:|--:|--:|--:|
| A | 189 | 1 | 59.157% | 59.729% | +0.572 pp |
| B | 178 | 22 | 56.589% | 57.273% | +0.684 pp |
| C | 395 | 1 | 62.065% | 62.277% | +0.213 pp |
| D (recipe locked before use) | 173 | 20 | 57.455% | 57.607% | +0.153 pp |
| **All 935, cross-fitted** | **935** | **44** | **59.581%** | **59.945%** | **+0.364 pp** |

A/B/C **were used to select the recipe**, so aggregating their scores with D is **selection-contaminated**; positive post-hoc cluster bootstrap intervals across all 935 are **descriptive only**. D was pre-registered with the locked recipe, but its 20-family descriptive 95% confidence interval **[−0.356, +0.734] pp** includes zero. There is **no independently confirmed statistical superiority**.

## What has *not* been proven

- We have not scored, trained on, decrypted or unsealed the **original publisher final TEST** for this research track. Do not touch it without an independently reviewed, authorized final protocol.
- The 128-complex development VALIDATION is a reused panel: no optimizer was run on it, but it was repeatedly used to inform model development.
- No direct evidence for true binding affinity, functional improvement, epitope specificity, de novo candidate success, RFdiffusion-generated-pose robustness, mutation fitness, or clinical usefulness.
- We lack exact-redundancy and homolog overlap audits against *upstream pretrained* checkpoint training corpora.
- The +11.80 pp gain between CMLM and FIT-trained no-graph system **cannot be causally assigned to frozen ESM-2 alone**. No matched FIT-trained `CMLM + correction head, no ESM-2` control yet; similarly no separate structural-projection-only ablation.
- A generic uncertainty/disagreement-based score blend is **not in itself established as a novel graph neural network method**.

## Prior art that must be addressed, before novelty claims

- Zheng et al. **LM-Design (ICML 2023)**: structure-informed protein language model via lightweight structural adapter. https://proceedings.mlr.press/v202/zheng23a.html
- **IgDesign (ICLR 2024 GEM workshop)**: antibody-focused ProteinMPNN-derived structural model coupled with ESM-2 via adapters and cross attention; related training/inference concept. https://openreview.net/pdf?id=awGfgUJdQY
- Li et al. **Benchmarking inverse folding models for antibody CDR sequence design** (PLOS ONE 2025): compare ProteinMPNN, LM-Design, AntiFold, ESM-IF, focus on CDRs, sequence-recovery, mutation-effect and antigen-dependence analysis. https://pmc.ncbi.nlm.nih.gov/articles/PMC12136355/
- **AntiBMPNN** (2025): antibody-specific 3D graph/MPNN with sequence prediction. https://pmc.ncbi.nlm.nih.gov/articles/PMC12463024/
- Janusz et al. **Benchmarking antigen-aware inverse folding methods for antibody design** (2026): explicitly tests whether structural inverse-folding models provide value in realistic antibody discovery. https://pubmed.ncbi.nlm.nih.gov/42094794/

These are **background/prior-art examples**, not yet a completed exhaustive exact-mechanism novelty screen. Our current results are not directly comparable to their reported accuracies because targets, CDR masks, native inputs, datasets and evaluation protocols differ.

## Ranked next experiments — do not tune on the used VALIDATION

**P0. Mechanism/attribution** (new train-only family splits and matched budgets): compare `CMLM+correction without ESM-2`, `CMLM+ESM-2+correction no graph`, `+mean interchain graph`, `+GATv2`, and a parameter-matched extra no-graph ensemble, all using the **same frozen split and identical seeds**. Test whether simple ensemble diversity, rather than antigen edge attention, explains the +0.4 pp. No change to final TEST.

**P1. CDR-specific and antigen-specific sensitivity**: annotate genuine CDR-H1/H2/H3 and framework residues with a pinned antibody-numbering tool; report native recovery, NLL and sample counts for each (especially CDR-H3 and antigen contacts), not just overall interface. Run antigen-feature-shuffle/geometry-null **inference perturbations** on heldout models to determine whether learned graph uses correctly aligned target signals; compare to mean graph and matched no-graph ensembles.

**P2. Source/pretraining overlap audit**: exact PDB and antibody/antigen sequence identity, family/homolog clustering, release dates vs pretrained checkpoint data; document unknown pretraining data explicitly. Repeat matched comparisons on new accession/target families, frozen before model selection.

**P3. New independent comparison**: evaluate ProteinMPNN, AntiFold, LM-Design, ESM-IF1 and, where input conditioning is comparable, IgDesign against our method on the **same** external antibody-specific benchmark, same allowed inputs, antibody/CDR split and sequence-recovery metric. A meaningful improvement against published baselines is much more persuasive than improvement over our own no-graph variant.

**P4. Robustness on imperfect structures**: controlled coordinate perturbation and independently predicted complex structures, with *no* native antibody sequence leakage. Report gain as geometry quality changes. This tests whether using graph information could be relevant to generated poses; it does **not** establish binding.

**P5. Only then, publication decision**: require a prospectively frozen hypothesis, independent family-heldout benchmark, an effect size larger than uncertainty and multiple-comparison noise, mechanism-specific controls and prior-art differentiation. A small but reliable result *could* support a narrow methodological or negative-to-positive-transfer paper; the current evidence is not enough for a strong new binder-design claim.

## GitHub organization and preservation

- Current experiment chain: draft PRs **#26–#35**, from V65 to V74, deliberately based one on another. They are **not merged into main**; review newest branch `research/v74-validation-only-component-ablation-20261028` to see the complete ancestry.
- Root `README.md` and `STATUS.md` describe the separate historical **V49 and September research paths** and are *not a current V65–V74 status summary*. This index is authoritative only for the **V65–V74 track**, not for RA-SACT.
- Checkpoint binaries, logs, protocols and negative records should be preserved; do **not** squash/rewrite historic negative branches, delete original PR #5/#6, upload confidential sequences, or silently replace the sealed test.
- Dataset and environment are not fully packaged as a single-command public reproduction: large private FIT/VAL assets, trusted pretrained CMLM checkpoint, specific Python/ByProt/ESM versions and the privacy constraints are still external. Treat the GitHub chain as an evidence archive, not yet a clean reproducibility release.

**Next action for a collaborator:** focus on P0 + P1 and strict leakage audit; only after matched graph-specific effect is demonstrated should larger models or additional graph architecture complexity be considered.
