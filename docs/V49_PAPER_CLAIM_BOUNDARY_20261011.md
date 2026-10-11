# V49 RA-SACT manuscript claim boundary — 2026-10-11

## Frozen central claim

The strongest defensible paper claim is:

> We study low-shot partner-calibrated mutation-landscape completion, in which complete mutation-response landscapes from related interaction contexts and a small calibration panel from a previously unseen context are used to predict the remainder of that context's landscape. RA-SACT adds a training-only reliability policy that admits partner-sequence-informed transfer only when source data support a sequence/landscape relationship and otherwise returns the matched experimental-only calibrated-transfer predictor exactly.

## Evidence sentence

> In the historical JUN/bZIP executable, the source-only gate admitted sequence transfer and RA-SACT improved macro Spearman from `0.6153` to `0.6309` with a paired 95% CI excluding zero; a post-hoc literal-freeze centered-calibration audit changed the exact predictions but retained all four frozen JUN pass criteria at Spearman `0.6295`; in MYO3 SH3 the gate rejected sequence transfer and exactly recovered the stronger experimental-only baseline; and in a prospectively frozen Rockefeller C144 antibody-escape confirmation, the gate again rejected sequence transfer before outer scoring and produced an untuned target Spearman of `0.4109` by exact ACST fallback.

## Claims that are allowed

- sparse target calibration can identify useful information in previously measured sibling/context mutation landscapes;
- sequence similarity is helpful in some partner families and harmful/unhelpful in others;
- a training-only source reliability test can be used to suppress an unsupported sequence-transfer channel;
- the historical frozen V49 policy retained a JUN sequence-aware gain while recovering the experimental-only SH3 baseline exactly;
- the JUN pass/fail conclusion is robust to replacing the historical raw calibration mismatch with the centered calibration mismatch written in the freeze, although the predictions are not byte-equivalent;
- the Rockefeller prospective result externally confirmed the fallback/protection behavior without post-score tuning;
- the full held-out-partner low-shot access regime remains potentially distinctive after the current exact-mechanism and two-pass literature audit;
- the historical specification/executable discrepancy was discovered post hoc, preserved, independently audited, and did not reverse the JUN R1 decision.

## Claims that are not allowed

- `first few-shot protein fitness predictor`;
- `first DMS transfer method`;
- `first partner-aware protein model`;
- `first multi-partner mutation model`;
- `first collaborative-filtering protein method`;
- `first mixture-of-experts/gating protein method`;
- `new attention mechanism`;
- `new matrix-completion mathematics`;
- `ESM-2/GATv2/RFdiffusion architecture` as the validated final method;
- `universally better than ACST`;
- `sequence always improves transfer`;
- `worldwide novelty proven`;
- `validated on the protected PINDER final holdout`;
- `the historical JUN scorer exactly implemented the centered V49 freeze equation`;
- `one byte-identical SACT parameterization generated JUN, SH3 and Rockefeller evidence`;
- `KRAS provided an independent external confirmation`.

## How to describe novelty

Use:

- `potentially distinctive access regime`;
- `conservative regime-adaptive transfer policy`;
- `prospectively controlled cross-regime evidence`;
- `no exact formulation collision identified in our current search`.

Avoid:

- `unprecedented`;
- `never done before`;
- `first ever`;
- `globally unique architecture`.

## Architecture identity

The final validated core is **RA-SACT**, a non-parametric calibrated-transfer policy. The project history includes ESM-2, GATv2, structure and design experiments, but those components are not part of the final validated V49 predictor and should not be inserted into the method diagram merely to make the architecture appear more complex.

For paper-facing prospective definition, use the centered-calibration/divisor-form SACT equation frozen for V49 and used prospectively in Rockefeller. For historical reproduction, state explicitly that JUN inherited V36's raw calibration MSE and SH3 V37 used a calibration multiplier. The historical freeze and scorer must not be rewritten to erase this discrepancy.

## Publication status

Current status: **publication candidate under a narrow problem/formulation claim, with a disclosed implementation-fidelity limitation; not a demonstrated novel mathematical operator**.

The paper is strongest if framed as:

1. a new or underexplored experimental prediction setting;
2. a simple auditable transfer baseline that is already strong;
3. a sequence-aware extension that can help but exhibits negative transfer;
4. a source-only reliability policy that decides when to admit that extension;
5. prospectively controlled evidence showing both the gain regime and the fallback regime;
6. transparent post-hoc auditing showing that a discovered specification/executable mismatch does not reverse the frozen JUN decision.
