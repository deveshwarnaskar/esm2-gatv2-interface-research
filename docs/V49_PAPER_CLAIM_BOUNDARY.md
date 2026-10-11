# V49 RA-SACT manuscript claim boundary

## Frozen central claim

> We study low-shot partner-calibrated mutation-landscape completion, in which complete mutation-response landscapes from related interaction contexts and a small calibration panel from a previously unseen context are used to predict the remainder of that context's landscape. RA-SACT adds a training-only reliability policy that admits partner-sequence-informed transfer only when source data support a sequence/landscape relationship and otherwise returns the matched experimental-only calibrated-transfer predictor exactly.

## Evidence sentence

> In JUN/bZIP, the source-only gate admitted sequence transfer and RA-SACT improved macro Spearman from `0.6153` to `0.6309`, with a paired 95% CI excluding zero; in MYO3 SH3, the gate rejected sequence transfer in all frozen folds and exactly recovered the stronger experimental-only baseline; and in a prospectively frozen independent human cyclin/SCAPER test, the gate again rejected the sequence channel before B3 outer scoring and RA-SACT returned ACST exactly at Spearman `0.8579` while the sequence-aware SACT expert scored `0.7843`.

## Claims currently supported

- sparse target calibration can expose useful information in previously measured sibling/context mutation landscapes;
- sequence similarity is useful in some partner/context families and harmful or unhelpful in others;
- a source-only reliability test can suppress an unsupported sequence-transfer channel;
- the frozen V49 policy preserves the JUN sequence-aware gain and recovers the experimental-only SH3 baseline exactly;
- frozen ablations support the interpretation that JUN benefit is largely sequence-channel-driven and that SH3 requires conservative fallback;
- a preregistered, non-sensitive, independent cyclin/SCAPER test prospectively confirms the fallback/protection policy without post-score tuning;
- no exact collision for the complete access-regime + reliability/fallback formulation was identified in the current literature audit.

## Claims not supported

Do not claim:

- first few-shot protein fitness predictor;
- first DMS transfer method;
- first multi-partner mutation model;
- first collaborative-filtering protein method;
- first mixture-of-experts/gating protein method;
- first target-aware source-selection method;
- new attention mechanism;
- new matrix-completion mathematics;
- sequence similarity as a new idea;
- ESM-2/GATv2/RFdiffusion as components of the validated final method;
- universal superiority over ACST;
- sequence always improves transfer;
- two independent positive sequence-gain families;
- cyclin/SCAPER as an identical full-protein replication;
- worldwide novelty proven;
- validation on the protected original final holdout.

## Independent-confirmation wording

Allowed:

> A preregistered independent cyclin-docking experiment provided orthogonal motif-level confirmation of RA-SACT's fallback behavior: the source-only gate rejected sequence-aware transfer before outer scoring, RA-SACT returned the matched experimental-only expert exactly, and the rejected SACT expert was substantially worse on the held-out target.

Avoid:

> RA-SACT independently outperformed ACST on cyclins.

That statement would be false because RA-SACT and ACST are exactly equal by policy on the independent target.

## How to describe novelty

Prefer:

- `potentially distinctive access regime`;
- `conservative regime-adaptive transfer policy`;
- `source-only negative-transfer safeguard`;
- `prospectively controlled cross-regime evidence`;
- `orthogonal independent confirmation of fallback behavior`;
- `no exact formulation collision identified in the current search`.

Avoid:

- `first ever`;
- `globally unique architecture`;
- `unprecedented`;
- `novel mathematical operator`.

## Architecture identity

The validated final core is **RA-SACT**, a non-parametric calibrated-transfer policy. ESM-2, GATv2, RFdiffusion, structure-generation, and binder-design modules are not part of the validated V49 core and must not be placed in the final architecture diagram merely to make the method appear more complex.

## Publication framing

The paper is strongest when structured around:

1. an underexplored prediction/access setting;
2. a strong experimental-only calibrated-transfer baseline;
3. a sequence-aware extension that can help but can also exhibit negative transfer;
4. a source-only reliability policy deciding whether to admit that extension;
5. JUN positive-branch evidence plus SH3 negative-transfer evidence;
6. frozen mechanistic ablation;
7. preregistered independent cyclin/SCAPER fallback confirmation;
8. reproducibility, outcome isolation, and explicit failed qualification attempts;
9. narrow novelty language.

## Current publication status

**PUBLICATION-CANDIDATE under the narrow claim above.**

This does not mean acceptance is guaranteed, worldwide novelty is proven, or the evidence is complete for every venue. The largest remaining scientific weakness is that independent confirmation is motif-level and fallback-only rather than a second full-protein positive sequence-aware result. That is a manuscript limitation and high-value follow-up, not a reason to restart V50 architecture search.
