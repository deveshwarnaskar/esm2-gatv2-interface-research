# V49 KRAS independent-confirmation attempt — qualification result — 2026-10-11

**Final status: `KRAS_CONFIRMATION_ABORT_INTEGRITY`. No RALGDS outer score was produced.**

The KRAS confirmation was preregistered before successful target scoring and executed in GitHub Actions run `38137934239` at head `b40aaf361bf143e500dc9f1622ed9bf7b18303db` on the parallel branch `research/v49-publication-readiness-gpt56-20261011`.

## Qualification result

The frozen rule required at least `3,000` canonical single substitutions with finite values shared exactly across all six KRAS interaction contexts.

The first execution found an exact six-context shared finite intersection of:

`2,797`

Therefore the frozen qualification criterion failed and the runner stopped before target calibration/model construction/outer scoring.

Per the preregistered stop rule, the `3,000` threshold is **not** relaxed to rescue the candidate and RALGDS is not replaced by another target.

## Workflow-note correction

The GitHub Actions shell command piped the Python runner through `tee` without `pipefail`, so GitHub labeled the runner step itself as successful even though Python raised the qualification exception. The subsequent integrity step failed because no result JSON existed. The job-level conclusion is correctly `failure`.

This is a CI reporting defect only. It does not alter the scientific qualification result: the Python traceback records `insufficient exact shared mutation intersection: 2797` and no outer score was generated.

## Historical independence audit

After the abort, repository history was rechecked and a previous KRAS experiment was found:

- branch: `research/v28-kras-acst-independent-replication-20261010`
- head: `9e0b4907547dae0f819ac7ae995a2443c3395225`
- commit message: `Record corrected V28 KRAS ACST result`

Consequently, even if the new qualification geometry had passed, KRAS would not qualify as a genuinely untouched external family for the publication-readiness gap being addressed here.

## Integrity statement

- architecture changed: **false**
- V49 grids/gate changed: **false**
- qualification threshold relaxed: **false**
- target outer score obtained: **false**
- post-hoc tuning: **false**
- original protected PINDER holdout opened: **false**

The failed attempt is preserved as negative evidence and must not be rewritten as a successful independent confirmation.
