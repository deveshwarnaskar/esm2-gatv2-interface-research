# Real-data homolog transfer audit (V51)

Source: Somermeyer et al., eLife 2022, avGFP and amacGFP published brightness genotypes. These are benign fluorescence measurements, not protein-binding data.

The experiment compares cross-homolog measured SINGLE-mutation effects using original author pseudo-aligned residue numbers, identical starting AA and replacement AA, plus 12 target-measurement calibration ablations. Both assay backgrounds differ naturally by ~18% sequence identity loss. This is *not* an experimental test of a 20-mutation de novo design.

The raw third-party data files are not committed. Use the authors' source files with hashes listed in V51_TRANSFER_RESULTS_AND_DECISION.md. Run Python 3.12 stdlib scripts test_transfer.py and run_transfer.py (arguments --av, --amac, --out).

Outputs:
- homolog_transfer_result.json: full 30-split diagnostics, paired matching, cluster bootstrap;
- V51_TRANSFER_RESULTS_AND_DECISION.md: interpretation, missing-data contract, novelty caveats.

Seven original internal V49→GATv2→ESM-2 software tests were also rerun and passed locally, separately from this fluorescence data test.
