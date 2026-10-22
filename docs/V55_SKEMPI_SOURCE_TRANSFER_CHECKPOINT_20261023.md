# V55 SKEMPI source-only transfer feasibility and independence warning (2026-10-23)

**Checkpoint type:** retrospective, predeclared **baseline-control** audit. **NOT** a trained ESM-2/GATv2/V49 result, independent replication, de novo protein-design gain, or publication-ready novelty claim.

## Frozen, provenance-tracked source

- Official SKEMPI2 CSV: https://life.bsc.es/pid/skempi2/database/download/skempi_v2.csv
- Official cleaned structures: https://life.bsc.es/pid/skempi2/database/download/SKEMPI2_PDBs.tgz
- Original CSV SHA256: `76f8e60d09eaa4f05fb265063886859a86895c0b2fb225e31fe82928a883972d`
- Structure archive SHA256: `82418131a3864aa8484ea6ec300e58f9bc0349e21530f83f7ce336b41589a95a`
- Candidate family and mutation-site eligibility was recorded on the *previous* commit (`6525de8`) before viewing transfer outcomes.

The source-only experimental control was executed on the user's Windows/WSL PC with script `scripts/v55_source_only_transfer_feasibility.py` (not yet pushed when the PC tunnel disconnected). Its full report is in `results/v55_source_only_transfer_feasibility.json` in the local V55 worktree. This note preserves observed summary results but is **not** a substitute for the executable and complete per-context JSON file.

## Frozen scope and outcome

- Original 5 name-based candidate protein families satisfying source-only count and backbone alignment screens.
- After requiring exact, positive wild-type/mutant binding measurements, numeric 273–350 K temperature and valid source-to-target residue mapping, **2 families and 7 held-out partner contexts** remained (939 candidate-family records passed initial numeric-temperature filters; 221 source records were excluded for invalid/unsupported temperature).
- No held-out partner measurements were used to fit source estimates. Source-median values used the exact matching amino-acid mutation reported in other partner contexts, with the entire held-out partner excluded.
- **Mean Spearman:** 0.6555797847142896 across 7 scored held-out contexts.
- **Mean MAE:** 0.9085962157097424 for source-median transfer, versus 1.5478243093554327 for a zero-mutation-effect baseline. A source-global-mean control had MAE 1.2993466676085856.
- These are descriptive means across a *small non-independent exploratory set*. They are **not** V49, structure-GATv2 or de novo performance metrics.

## Source-publication dependence discovered after the outcome

An exploratory post-outcome publication-overlap audit, `scripts/v55_audit_partner_independence.py`, reported that **6 of 7** held-out contexts share one or more publication reference IDs with their sources (the other does not). No exact tuples of mutation identity + wild-type affinity + mutant affinity + temperature were duplicated between these contexts and their sources.

Thus the above positive baseline is **not independent external confirmation**. Sources and held-out contexts are not demonstrably publication-disjoint; related experimental conditions or source reuse could explain part of the observed transfer.

A stricter source-reference-disjoint sensitivity must be run and published regardless of its sign, along with complete per-context coverage, before any claim that this result supports a response-conditioned architecture. A subsequent trained model needs a truly separate homolog/assay-family-held-out protocol and matched plain ESM-2, ordinary GATv2, source-only transfer and late-fusion controls.

## What is currently completed and what is not

1. **COMPLETED:** V49->GATv2->ESM-2 internal integration already exists in other branches and prior 27-fit measured-response experiments reported no overall superiority.
2. **COMPLETED:** separate V54 geometry-only training; no convincing improvement.
3. **COMPLETED:** V55 source structural evidence eligibility/provenance checks, all 345 cleaned structures parsed, 4,829 exact-affinity single variants with full mutated-residue N/CA/C and 5 provisional multi-partner families.
4. **COMPLETED locally:** V55 source-median feasibility and publication-overlap analyses; original seal preserved.
5. **NOT DONE:** reference-disjoint sensitivity, training a new validated V49-ESM-2/GATv2 model on SKEMPI, de novo benchmark, independent confirmation, and novelty/publishability substantiation.

### Preservation

The original sealed final holdout, prior PR #5 and #6 negative checkpoints, original PINDER test and validation data, and all V49-V54 branches remain unmodified. The V55 public data archive remains only on the user's D: drive; only audit metadata and scripts are intended for Git.
