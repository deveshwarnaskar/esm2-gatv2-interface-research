# V19 reference-conditioned transition kernel — JUN independent-source confirmation freeze — 2026-10-10

**Status: FROZEN BEFORE FIT. Novelty claim: NONE. V8 confirmation and original project validation/final holdout remain SEALED.**

The bZIP54 mechanism gate passed for the reference-conditioned transition kernel K. This confirmation uses Bendel et al. 2024 JUN/bZIP data (DOI `10.1038/s41467-024-53195-4`), a different experimental source from GSE306110. The JUN source was previously inspected for structural-context and Hodge gates, so this is independent-source development replication, not a pristine final holdout.

Use exactly the same JUN cohort and split already frozen for the Hodge independent-source gate: source QC only (`filt == FALSE`, no stop), canonical single-AA JUN substitutions, direct measured `fitness`, and substitutions complete across all 52 physical partner contexts. The frozen cohort previously yielded 294 complete substitutions from 579 candidate substitutions. Six target-group folds are the same alphabetical round-robin split.

Representation is unchanged: frozen ESM-2 8M layer-6 JUN residue embeddings plus partner mean-pooled embeddings, outcome-free deterministic PCA to 16 site + 16 partner dimensions. Optimization is fixed at seed `20261010`, Adam `lr=1e-3`, weight decay `1e-4`, 20 epochs, batch 32, centered MSE plus target-choice CE/log(n_train_targets), with no early stopping or hyperparameter search.

Models:
- B: the frozen target-aware scalar ordered `(w,m)` scorer from the prior JUN gate.
- C: the original V19 target-aware state-potential model.
- K: the reference-conditioned normalized transition kernel. K uses the same pair-conditioned score class/budget as B, but fixes `q(w->w)=0` and defines the actual 20-AA refinement distribution `K(a|w,B,T)=softmax_a[log P0(a|B)+q(w->a|B,T)]`. The measured mutation score is the log-odds from that same kernel; across alternative targets its ranking is exactly the directed score because the target-independent structural-prior difference is constant.

Primary metric: mutation-macro Spearman across each fold's 8-9 held-out target contexts, macro-averaged equally across the six folds. Descriptive centered RMSE and top-1 are also reported.

Advance independent-source replication only if all are true:
1. K beats C in macro Spearman;
2. K is within 0.01 of B or exceeds B;
3. paired 20,000-mutation bootstrap lower bound for K-C is > 0;
4. K beats C in at least 4 of 6 target folds;
5. kernel normalization/log-odds sanity remains <=1e-6.

No threshold, width, loss, epoch, split, or representation may be changed after seeing this result. A pass supports target-family replication of the mechanism but still does not establish historical novelty or prospective wet-lab binder success.
