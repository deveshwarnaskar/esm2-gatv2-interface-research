# V49 RA-SACT manuscript claim boundary

## Frozen central claim

> We study low-shot partner-calibrated mutation-landscape completion, in which complete mutation-response landscapes from related interaction contexts and a small calibration panel from a previously unseen context are used to predict the remainder of that context's landscape. RA-SACT adds a training-only reliability policy that admits partner-sequence-informed transfer only when source data support a sequence/landscape relationship and otherwise returns the matched experimental-only calibrated-transfer predictor exactly.

## Evidence sentence

> In JUN/bZIP, the source-only gate admitted sequence transfer and RA-SACT improved macro Spearman from `0.6153` to `0.6309`, with a paired 95% CI excluding zero; in MYO3 SH3, the gate rejected sequence transfer in all frozen folds and exactly recovered the stronger experimental-only baseline; and in a prospectively frozen independent human cyclin/SCAPER test, the gate again rejected the sequence channel before B3 outer scoring and RA-SACT returned ACST exactly at Spearman `0.8579` while the sequence-aware SACT expert scored `0.7843`.

## Supported claims

- sparse target calibration can expose useful information in measured sibling/context landscapes;
- sequence similarity is useful in some regimes and harmful or unhelpful in others;
- a source-only reliability test can suppress an unsupported sequence-transfer channel;
- V49 preserves the JUN sequence-aware gain and exactly recovers the stronger experimental-only SH3 fallback;
- frozen ablations support the mechanism interpretation;
- a preregistered independent non-sensitive cyclin/SCAPER test confirms fallback/protection without post-score tuning;
- no exact collision for the complete narrow access-regime + reliability/fallback formulation was identified in the current literature audit.

## Unsupported claims

Do not claim first-ever few-shot fitness prediction, DMS transfer, multi-partner prediction, collaborative filtering, mixture/gating, target-aware source selection, new attention/matrix-completion mathematics, universal superiority, universal sequence benefit, worldwide novelty, or validation on the protected original holdout.

Do not describe ESM-2, GATv2, RFdiffusion, ProteinMPNN, or structure-generation as components of validated V49.

## Independent-confirmation wording

Allowed:

> A preregistered independent cyclin-docking experiment provided orthogonal motif-level confirmation of RA-SACT's fallback behavior: the source-only gate rejected sequence-aware transfer before outer scoring, RA-SACT returned the matched experimental-only expert exactly, and the rejected SACT expert was substantially worse on the held-out target.

Do not say RA-SACT independently outperformed ACST on cyclins; RA-SACT and ACST are exactly equal there by policy.

## Novelty wording

Prefer:

- `potentially distinctive access regime`;
- `conservative regime-adaptive transfer policy`;
- `source-only negative-transfer safeguard`;
- `prospectively controlled cross-regime evidence`;
- `orthogonal independent confirmation of fallback behavior`;
- `no exact formulation collision identified in the current search`.

Avoid `first ever`, `globally unique`, `unprecedented`, or `novel mathematical operator`.

## Publication framing

1. underexplored prediction/access setting;
2. strong experimental-only calibrated-transfer baseline;
3. sequence-aware extension that can help or harm;
4. source-only reliability policy deciding whether to admit it;
5. JUN positive branch plus SH3 negative-transfer evidence;
6. frozen mechanistic ablation;
7. preregistered independent cyclin/SCAPER fallback confirmation;
8. reproducibility/outcome isolation and retained failed qualification attempts;
9. narrow novelty language.

## Current status

**PUBLICATION-CANDIDATE under the narrow claim above.**

The largest remaining scientific weakness is that independent confirmation is motif-level and fallback-only rather than a second full-protein positive sequence-aware result. That is a limitation and high-value follow-up, not a reason to restart V50 architecture search.
