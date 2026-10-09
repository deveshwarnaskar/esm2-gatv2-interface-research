# Recovery checkpoint: independent V18 audit

Read `docs/V18_INDEPENDENT_MECHANISM_AND_RESULT_VERDICT_20261009.md` and check live branch heads before any continuation. Repository evidence is authoritative. Preserve concurrent work; do not merge, force-push, restart completed failed runs, or open the original final holdout.

Concurrent V18 negative source: `244683872160be0e328dfd407ef33fe927b6c26c`, branch `research/v18-odd-swap-set-residual-20261009`. The result is complete, not pending. It uses `v18_smoke.py` and the earlier 0.0005 freeze. Its later separate 0.005 freeze/runner remain preserved; the result fails both. Do not run the second recipe merely because it exists.

Independent result verification reconstructed five evaluation aggregates and four paired point estimates from exact-hash saved rows. Gain `1.338063454141423e-7`; required `0.0005`. The source Git blob and SHA256 are pinned in the verifier. V18 actual NLL is slightly worse than the frozen base; top-1 unchanged and top-5 below the base. No physical improvement or historical originality is established.

Independent generic-array audit passed 135 cases and nine ranks, byte-identical repeat. Production-form anti-collapse witness confirms that nonlinear pre-pooling retains a real distinction from V17. Odd pooling still loses centrally symmetric token information; skew changes are invisible to all pair contrasts. Do not turn an arbitrary-array witness into an unproved production or whole-model failure claim.

Novelty remains UNPROVED; the generic encoder is within established Deep Sets/Janossy pooling families. No cleared successor exists. The scientific next step is a separately motivated limitation and distinct mechanism, with an endpoint able to observe its claim. More version numbers and retrospective recipe adjustments cannot supply that evidence.

The audit added generic mathematics and saved-result checks only, with no new model fit, sequence/pose generation, holdout access or source-result changes. PyTorch is absent locally. Production Torch tests and bootstrap RNG were not rerun. PR #5/#6 and all prior negative checkpoints are preserved.

Reproduce mathematics with `python3 scripts/research_audit/audit_odd_set_limits.py --output /tmp/checks.json`. Fetch the source result at the pinned commit and verify it with `python3 scripts/research_audit/verify_v18_smoke_arithmetic.py --source /path/to/result.json --output /tmp/verification.json`. The verifier rejects altered source bytes. Compare with outputs under `results/v18_independent_audit_20261009/`.
