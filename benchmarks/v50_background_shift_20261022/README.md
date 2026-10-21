# V50 experimental coverage audit

This isolated research branch audits benign published GFP multi-mutant observations. It does not claim a new protein, 20-mutation functional success, V49 applicability on GFP, or enhanced binder design.

Run in Ubuntu 24.04:
    python3 benchmarks/v50_background_shift_20261022/test_assay_audit.py
    python3 benchmarks/v50_background_shift_20261022/assay_audit.py --input data/external/orthologous_gfp_aminoacid_brightness.csv --out benchmarks/v50_background_shift_20261022/orthologous_gfp_audit_result.json --target-substitutions 20

The 8MB raw third-party data file is excluded from Git. Download from Somermeyer et al. eLife 2022 repository at:
https://github.com/aequorea238/Orthologous_GFP_Fitness_Peaks

See BACKGROUND_SHIFT_RESEARCH_PLAN.md for methodology, novelty/prior-art cautions and go/no-go gates.
