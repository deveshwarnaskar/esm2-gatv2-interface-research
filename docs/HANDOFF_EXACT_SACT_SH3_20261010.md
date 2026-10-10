# Immediate handoff: raw V36 operator on SH3

Read `docs/EXACT_SACT_SH3_RESULT_20261010.md` on branch `research/independent-exact-sact-sh3-gate-20261010`.

**Outcome: formal FAIL.** Exact raw-calibration operator: SACT 0.769551, matched beta=0 0.770513, original simple selector 0.766110. Sequence increment −0.000962, partner CI [−0.004694,0.001307]; simple-selector increment +0.003441, CI [−0.002632,0.009092]. SACT wins on 6/8 partners and selects beta>0 in 4/4 folds, but both required superiority intervals fail. Do not promote it or tune this result.

Protocol commit `0b5b89c5e4b1a74c242b48e6e82eeea410fd3792` was pushed before these scores. Baselines reproduce exactly. All mutation/site counts, source/held partner access, sequence matrices, inner rankings, panel metrics and partner-bootstrap CIs are committed.

**Source limit is preserved.** Original TSV hash 424a0d... was not recoverable from tracked GitHub content, so strict source-identical replication remains BLOCKED. This separate experiment transparently pins the eight canonical UniProt records and actual TSV bytes before scoring; all gene identities and published lengths match, with full entry/sequence version metadata. It tests the exact raw operator using independently sourced sequence metadata, not the concurrent V37 protocol or an original-hash substitute.

**Runnable package is complete:** `research/exact_sact_sh3_20261010/README.md`, model card, source pins/fetcher and benchmark runner; reusable predictor `src/interface_esm/sequence_anchored_transfer.py`. Focused tests 14 passed, full inherited suite 250 passed, 3 existing skips.

The controlled JUN sequence gain remains positive; SH3 supplies a failed generalization gate. Worldwide novelty and de-novo binder experimental success remain unestablished. Preserve PR #5/#6, all previous results and the protected final holdout. Do not create another arbitrary architecture or rescue these gates with post-hoc tuning.
