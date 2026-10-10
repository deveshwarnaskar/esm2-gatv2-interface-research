# V19 Hodge-projected successor — JUN independent-source gate implementation freeze — 2026-10-10

**Status: FROZEN BEFORE FIT. Novelty claim: NONE. V8 confirmation and original validation/final holdout remain SEALED.**

This gate uses Bendel et al. 2024 JUN/bZIP data (DOI `10.1038/s41467-024-53195-4`) as an independent experimental source from GSE306110. The source was previously inspected for a different structural-context question, so this is development/external replication evidence, not a pristine final holdout.

Cohort rule: source QC only (`filt == FALSE`, no stop), exact canonical one-AA JUN substitutions, direct source `fitness` finite, and the same exact substitution must have finite `fitness` in all 52 quantified physical partner contexts. No effect-size filtering. Physical partner sequences come only from pinned `TableS1_wt_partners_barcodes.txt`; workbook target-code strings are not protein sequences.

Frozen representation: ESM-2 8M layer 6 embeddings only. Reuse the already-pinned 8M embeddings only if source partner sequences match byte-for-byte by amino-acid string and JUN matches exactly. Use JUN residue embedding at the mutated position and partner mean-pooled embedding. Outcome-free deterministic orthogonal-iteration PCA reduces site to 16 and partner to 16 dimensions; context is 32-D. Candidate amino acids use learned 16-D embeddings.

Models: A target-independent normalized state potential; B target-aware scalar ordered `(w,m)` scorer; C original V19 target-aware state-potential model; H target-aware ordered pair network `G(a,b)` antisymmetrized and Hodge-projected to `H(a)=mean_b A(b,a)`, then used in the normalized 20-AA design distribution. A/B/C/H use context hidden width 64 and terminal hidden width 32; no auxiliary target classifier or direct unprojected edge loss is allowed for H.

Six target-group folds: sort the 52 partner names alphabetically and assign round-robin to folds 0..5. Every fold holds out 8-9 complete target contexts for every mutation. Outcome-free PCA may use all known sequences, but no held-out assay values enter fitting.

Optimization is fixed: seed `20261010`; Adam `lr=1e-3`, weight decay `1e-4`; 20 epochs; mutation-panel batch size 32. For each training mutation panel, predict all training targets. Quantitative loss is within-panel centered MSE. Add target-choice cross-entropy from `softmax(y)` to `softmax(pred)`, divided by `log(n_train_targets)`. No early stopping or hyperparameter search.

Primary metric: for every mutation and fold, Spearman correlation across that fold's 8-9 held-out target contexts, then mean over mutations within fold and equal macro-average across the six folds. A has exact zero target-ranking information and is assigned Spearman 0.0 by convention. Descriptive metrics: centered-profile RMSE and measured-top-target top-1 accuracy within each held-out fold.

Bootstrap: deterministic 20,000 mutation-panel resamples, preserving the six target folds, for paired H-C, H-B and H-A differences.

Advance H only if all hold: (1) H-C mean Spearman > 0 and its paired bootstrap mean is positive; (2) H is within 0.02 Spearman of B; (3) H-A bootstrap 95% lower bound > 0; (4) H beats C in at least 4/6 held-out target folds. Failure preserves the direct V19 near-miss and stops this Hodge successor on JUN; no width/loss/epoch retuning on this endpoint.
