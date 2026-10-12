# V49 core reference verification — 2026-10-12

This file records submission-facing checks of the core references used to position RA-SACT. It is bibliography bookkeeping only and does not modify V49.

## Verified core references

1. **Notin P, Weitzman R, Marks DS, Gal Y.** ProteinNPT: Improving Protein Property Prediction and Design with Non-Parametric Transformers. *Advances in Neural Information Processing Systems 36 (NeurIPS 2023).* DOI: `10.52202/075280-1458`. Verified against the official NeurIPS proceedings page.

2. **Beck J, Surana S, McAuliffe M, Bent O, Barrett TD, Garau-Luis JJ, Duckworth P.** Metalic: Meta-Learning In-Context with Protein Language Models. *International Conference on Learning Representations (ICLR 2025).* Verified against the official ICLR proceedings page.

3. **Teufel F, Kollasch AW, Huang Y, Winther O, Yang KK, Notin P, Marks DS.** Few-shot Protein Fitness Prediction via In-context Learning and Test-time Training. *arXiv* `2512.02315` (2025). DOI form: `10.48550/arXiv.2512.02315`. Verified against the arXiv record.

4. **Zhou Z, Zhang L, Yu Y, et al.** Enhancing efficiency of protein language models with minimal wet-lab data through few-shot learning. *Nature Communications* 15, 5566 (2024). DOI: `10.1038/s41467-024-49798-6`. Verified against Nature Communications/PubMed.

5. **Chen L, Zhang Z, Li Z, Li R, Huo R, Chen L, Wang D, Luo X, Chen K, Liao C, Zheng M.** Learning protein fitness landscapes with deep mutational scanning data from multiple sources. *Cell Systems* 14(8):706–721.e5 (2023). DOI: `10.1016/j.cels.2023.07.003`. PMID: `37591206`. Verified against PubMed.

6. **Örd M, Winters MJ, Subbanna MS, et al.** High-throughput investigation of cyclin docking interactions reveals the complexity of motif binding determinants. *Nature Communications* 16:7622 (2025). DOI: `10.1038/s41467-025-62765-z`. PMID: `40817109`; PMCID: `PMC12356897`. Verified against Nature Communications/PubMed.

7. **Wang W, Yu Z, Yang E, Shi Z, Yu S, Hu J, Xu Y, Gong H.** From single-sequence structure prediction to protein fitness landscape through a composable, epistasis-aware mutation atlas. *bioRxiv* (2026). DOI: `10.64898/2026.09.24.753701`. Verified against bioRxiv.

8. **Wang J, Zhao Y, Wang Z, Cao X, Pan F.** TransE-MDTI: A Few-Shot Transfer Learning Framework for Mutation-Sensitive Drug-Target Interaction Prediction. In: *Proceedings of the 2026 6th International Conference on Bioinformatics and Intelligent Computing (BIC '26)*, pp. 955–960 (2026). DOI: `10.1145/3809986.3810135`. Verified against the ACM Digital Library record.

## Citation-policy consequence

These references support the conservative positioning used in the venue-specific manuscript:

- label-scarce/few-shot protein fitness is established;
- multi-source DMS transfer is established;
- mutation-aware few-shot transfer is established;
- partner-specific binding landscapes are biologically established;
- modern protein-fitness landscape prediction remains an active, crowded field.

None of these verified sources reproduces the exact RA-SACT combination of fixed mutable object, matched sibling-partner landscapes, wholly unseen target partner/context, tiny target calibration, source-only sequence/landscape reliability decision, and exact experimental-only fallback under target outer-score isolation.

This absence is evidence for a narrow potentially distinctive formulation, not proof of worldwide novelty.