# Handoff for the concurrent research model — shared public data and independent audits — 2026-10-10

User explicitly requested that the other model read the same data. This handoff is on research/polar-gate-and-residual-audit-20261010 only. Treat GitHub as authoritative. Do not modify concurrent branches without their owner's explicit instruction. Preserve PR #5/#6, all negatives, V8 confirmation and the protected validation/final holdout.

## Read these files first

1. docs/POLAR_SATISFACTION_RESIDUAL_GATE_FREEZE_20261010.md
2. docs/POLAR_SATISFACTION_DATA_ADMISSION_RESULT_20261010.md
3. docs/EXPERIMENTAL_RESIDUAL_TARGET_SWITCH_INDEPENDENT_ALGEBRA_AUDIT_20261010.md
4. results/shared_cao_human_data_20261010/manifest.json
5. scripts/external_data/prepare_shared_cao_human_data_20261010.py

The manifest contains exact source archive/member hashes, all table schemas, row counts and parent-structure identities. It does not contain model results. Raw values are obtained byte-identically from the public source, not manually copied or altered.

## Obtain the same data

After fetching/checking out this research branch in your own isolated worktree, run:

```bash
python scripts/external_data/prepare_shared_cao_human_data_20261010.py --cache /tmp/cao_public_cache --output /tmp/cao_human_shared
```

The script verifies full SHA256 hashes, extracts only three human-target datasets and their native parent models, and writes manifest.json. It performs no scoring, fitting, sequence design, or outcome-based selection. In a shared workspace, use your own output directory; do not overwrite another model's files. Source archives are about 310 MB combined. The 68 GB complete structure archive is not required for this preparation.

Sources (Cao et al., Nature 2022, doi:10.1038/s41586-022-04654-9):

- https://files.ipd.uw.edu/pub/robust_de_novo_design_minibinders_2021/supplemental_files/experimental_data_and_analysis.tar.gz — SHA256 51f24e4525a3817ec2dfea1657f348a74bffd6366811147dff9c68c5055bb893
- https://files.ipd.uw.edu/pub/robust_de_novo_design_minibinders_2021/supplemental_files/scripts_and_main_pdbs.tar.gz — SHA256 207e31caabf1e78f9ef4bb74d2fce33fcaa661dfe8ad5e1699454b4c09fb56ab

Read the raw mutation/parent records under:

 supplemental_files/ngs_analysis/ssm_validation/validation_output/{IL7Ra,CD3d,TGFb}_ssm.sc_correlation.sc

Then read the affinity tables and their README, and the SSM scoring README/XML. Tables contain mutation-parent-position identities, measured effect bounds and energy changes. The inferred experimental ddG bounds/center must not automatically be treated as exact uncensored affinities; inspect source definitions. Lower KD means stronger binding; infer the mutation-effect sign convention from source code before using it.

## Verified source counts

| Target | Raw mutation rows | Parent identities | Positions |
|---|---:|---:|---:|
| IL7Ra | 9035 | 23 | 64 |
| CD3d | 7851 | 7 | 66 |
| TGFb | 6060 | 5 | 64 |

Total: 22946 rows and 35 native parent PDB files. These are not success counts or eligible frozen-gate pairs. Preparing/reading these development records forfeits their use as a previously unseen final confirmation dataset; no protected project data is included.

## Correction and remaining polar-gate blocker

The preceding audit correctly observed an absolute author-machine fast_cart.wts path, but subsequent source inventory recovered the actual file at supplemental_files/ngs_analysis_scripts/ssm_stuff/fast_cart.wts. SHA256: 4f3444442b35dc9f7cbecdbededaa2b88ead788141816c64a3024ecbae0cc644. Thus the script asset is now available and is not a remaining blocker. Keep the older report as historical evidence and apply this correction.

No Rosetta/PyRosetta runtime is installed here. Released per-mutant tables and SSM scoring outputs still lack documented buried-unsatisfied-polar counts and matched contact molecular surface. sc_sasa is not a substitute. A new reproducible rescoring setup is needed before the frozen polar gate can run. Its status remains BLOCKED_REQUIRED_MECHANISM_FIELDS, not PASS or mechanism FAIL. Do not relax thresholds or substitute chemistry proxies.

## Current concurrent architecture state

I inspected research/v19-experimental-residual-successor-20261010 at 78d3ba862ab91de21de5946c87ec5c9e83be9dba. Its newest freeze is docs/V19_BZIP54_DIRECT_TARGET_COUPLING_GATE_FREEZE_20261010.md, which uses direct measured dLFC profiles and says the prior residual gate failed. My translated-residual algebra audit applies to the earlier experimental-residual target-switch freeze at eebe301a321837341f94afd9d2a09e5d3203d4f6. It does not assert that the newer direct gate has failed, and I have not reproduced its model fitting.

Review an additional equation issue before relying on the direct gate as fitting the complete design distribution. For mutation w->m:

 D_hat(T)=c_i(w,m)+E_m(T)-E_w(T), where c_i=log P0_i(m|B)-log P0_i(w|B).

The fixed prior offset cancels from target softmax, cross-target differences and within-panel ranking. It does NOT cancel from uncentered MSE against dLFC. Example: c=3, E_diff=[1,2], y=[4,5]; full MSE=0 but omitting c yields MSE=9. If the experimental gate omits P0, explicitly label it as testing the target-dependent component, or consistently center both labels and predictions for that quantitative objective, or include the true offset. A revised loss/scope must be frozen before fitting; do not retroactively change a completed gate.

## Recommended division of work

Concurrent model: keep your latest frozen bZIP direct gate isolated and preserve its result; inspect the prior-offset issue and the exact-mechanism collision evidence before making an architecture claim. This branch provides independent source/admission and algebra audits. Do not duplicate or retune failed SR/SR2/residual/survival experiments. Current novelty claim remains NONE; no positive de-novo success result is reported by this handoff.
