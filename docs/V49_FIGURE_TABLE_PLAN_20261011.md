# V49 RA-SACT publication figure and table plan — 2026-10-11

**Scope:** publication packaging only. Every plotted number must come from committed frozen results or reproducibility artifacts. This plan must not trigger architecture retuning, new target-outcome selection, or opening of the protected PINDER holdout.

## Figure 1 — Problem setting and RA-SACT decision architecture

### Panel A: low-shot partner-specific landscape completion

Show:

- one fixed mutable protein;
- several source partners/contexts with complete mutation-response landscapes;
- one previously unseen target partner/context;
- a small target calibration panel `A`;
- the disjoint unobserved/evaluation remainder `E` to be predicted.

The visual should emphasize that target evaluation outcomes are not available to gating or candidate selection.

### Panel B: source-only sequence-reliability gate

Show two source-only pairwise matrices:

- sequence distance `D_seq` from normalized Levenshtein distance;
- response-landscape distance `D_land = 1 - Spearman(y_i,y_j)`.

Then show the frozen gate:

`rho > 0` and one-sided Mantel `p < 0.05`, with exactly `5,000` permutations.

### Panel C: conservative expert selection

Show:

- gate ineligible -> exact ACST fallback;
- gate eligible -> compare source-only inner SACT vs ACST;
- SACT used only if best inner SACT score is strictly greater than best inner ACST score;
- tie -> ACST.

The panel should explicitly label the two sequence barriers:

1. source-only statistical eligibility;
2. source-only predictive usefulness.

**Primary source:** `docs/V49_FINAL_ARCHITECTURE_20261011.md`.

---

## Figure 2 — Internal cross-regime evidence: helpful vs harmful sequence transfer

### Panel A: JUN/bZIP

Plot paired macro-level summary or held-out-partner deltas from committed V49 outputs.

Required headline values:

- ACST Spearman: `0.6152611202`;
- RA-SACT Spearman: `0.6309003079`;
- delta: approximately `+0.015639`;
- paired 95% CI: `[0.0081278630, 0.0239528341]`;
- wins: `34/52`;
- gate eligible: `6/6` folds;
- sequence-aware expert selected: `6/6` folds.

Caption interpretation: sequence-aware transfer is useful in this regime and survives both frozen sequence barriers.

### Panel B: MYO3 SH3

Plot the historical always-on SACT result beside SIMPLE_SELECTOR and final RA-SACT.

Required headline values:

- always-on V37 SACT: approximately `0.758747`;
- SIMPLE_SELECTOR: `0.7661099865`;
- final RA-SACT: `0.7661099865`;
- gate ineligible: `4/4` folds;
- final RA-SACT prediction equals SIMPLE_SELECTOR exactly.

Caption interpretation: sequence transfer can be harmful; the final gate suppresses this negative-transfer regime.

### Recommended visual grammar

Use the same y-axis metric within each panel but do not imply direct biological comparability between JUN and SH3. Annotate gate state directly above each panel (`ELIGIBLE` vs `INELIGIBLE`).

**Primary sources:** `docs/V49_FINAL_EVIDENCE_TABLE_20261011.md`, `docs/V49_FINAL_ARCHITECTURE_20261011.md`.

---

## Figure 3 — Prospective Rockefeller confirmation

### Panel A: preregistered outcome-blind flow

Timeline-style diagram:

1. candidate family and target selection frozen;
2. target `C144` chosen before target outcome access;
3. 19-label support rule frozen;
4. source-only gate computed;
5. gate found ineligible (`rho=-0.0071428571`, one-sided `p=0.4093181364`);
6. exact ACST fallback selected (`KNN(k=2)`);
7. only then target evaluation outcomes scored;
8. no post-score tuning.

Include a transparent note that the first one-shot workflow stopped before outcome download because of a transcribed representation-hash typo and that the correction was documented pre-outcome with the scientific scorer/tests unchanged.

### Panel B: final prospective performance

Report:

- evaluation mutations: `1,927`;
- evaluation positions: `174`;
- RA-SACT = ACST Spearman: `0.4108744338`;
- position-block-bootstrap 95% CI: `[0.3315702976, 0.4883030476]`;
- centered RMSE: `0.1045070550`;
- top-50 overlap: `0.68`;
- RA-SACT minus ACST Spearman: `0.0`;
- post-score tuning: `false`.

The visual and caption must say this confirms **fallback/protection behavior**, not an external RA-SACT-over-ACST gain.

**Primary sources:** `docs/V49_REPRODUCTION_GUIDE_20261011.md`, `docs/V49_FINAL_EVIDENCE_TABLE_20261011.md`.

---

## Figure 4 — Evidence map and architecture-search closure

A compact lineage figure should distinguish:

- experimental-only calibrated-transfer core;
- positive JUN sequence-aware checkpoint;
- negative SH3 always-on sequence checkpoint;
- reliability-gating principle;
- frozen V49 RA-SACT R1;
- prospective Rockefeller confirmation;
- architecture-search stop.

Negative checkpoints must remain visible rather than being deleted from the story. The figure should convey that the final architecture is a response to both positive and negative evidence, not a cherry-picked terminal model.

Do not imply that ESM-2, GATv2, RFdiffusion, or ProteinMPNN are components of the validated V49 core.

---

## Table 1 — Final matched evidence

Use the committed final evidence table as the authoritative source. Suggested columns:

| System | Calibration budget | Gate state | Selected family | Baseline Spearman | RA-SACT Spearman | Delta / CI | Interpretation |
|---|---:|---|---|---:|---:|---|---|
| JUN/bZIP | 12 mutations | eligible `6/6` | SACT `6/6` | `0.615261` | `0.630900` | CI `[+0.008128,+0.023953]` | positive sequence regime |
| MYO3 SH3 | 19 AA measurements | ineligible `4/4` | exact fallback | `0.766110` | `0.766110` | exact equality | negative-transfer avoidance |
| Rockefeller C144 | 19 labels | ineligible | ACST `KNN(k=2)` | `0.410874` | `0.410874` | delta `0.0`; RA CI `[0.331570,0.488303]` | prospective fallback confirmation |

Do not pool these heterogeneous systems into one cross-system mean.

---

## Table 2 — Negative checkpoints and why they matter

Include at minimum:

- LLRC/SVD family: useful signal but no dependable advantage over simpler transfer;
- V30 CCRC SH3: point improvement but CI crosses zero;
- JUN SPRT successor: centered RMSE improved while the preregistered rank metric worsened significantly;
- ESM-2 SH3 prior: no robust improvement;
- unrestricted successor search: stopped by frozen architecture-search closure.

Purpose: show that negative evidence shaped the final conservative policy.

---

## Table 3 — Claim boundary

Two-column manuscript-control table.

### Supported

- low-shot partner-calibrated mutation-landscape completion as the studied access regime;
- sequence similarity can help in some partner families and hurt or fail to help in others;
- a source-only reliability policy can suppress an unsupported sequence-transfer channel;
- frozen V49 retained the JUN gain and exactly recovered the SH3 experimental-only baseline;
- Rockefeller prospectively confirmed fallback behavior without post-score tuning;
- no exact complete-formulation collision was identified in the current mechanism audit.

### Not supported

- first few-shot protein-fitness predictor;
- first DMS transfer method;
- first partner-aware or multi-partner protein model;
- first collaborative-filtering or gating protein method;
- universal superiority over ACST or PLMs;
- sequence always improves transfer;
- worldwide novelty proven;
- validation on the protected original PINDER holdout;
- ESM-2/GATv2/RFdiffusion as the validated final architecture.

**Primary sources:** `docs/V49_PAPER_CLAIM_BOUNDARY_20261011.md`, `docs/V49_EXACT_MECHANISM_NOVELTY_AUDIT_20261011.md`.

---

## Supplementary figures/tables

### Supplementary Figure S1 — Full V49 candidate grid and selection flow

Document the frozen ACST family and the full SACT grid:

- `tau in {0.1,1,10,100}`;
- `beta in {0,0.5,1,2,4,8,16}`.

### Supplementary Figure S2 — Gate diagnostics by outer fold

For each JUN and SH3 outer fold, display source-only `rho`, permutation `p`, gate eligibility, selected expert family, and held-out performance. Values must be extracted directly from committed V49 result artifacts.

### Supplementary Figure S3 — Rockefeller integrity and preregistration trail

Show frozen branch/commit, artifact hashes, pre-outcome hash amendment, repaired one-shot workflow, final immutable result, and sealed PINDER status.

### Supplementary Table S1 — Reproduction identifiers and hashes

Copy canonical workflow/run/artifact/hash identifiers from `docs/V49_REPRODUCTION_GUIDE_20261011.md` without modification.

### Supplementary Table S2 — Prior-art collision matrix

Rows should include ProteinNPT, METALIC, PRIMO, SynFit, GVP-MSA multi-source DMS transfer, FSFP, Pro-Maya/collaborative filtering, PPI mutation predictors, and generic source-selection/gating literature. Columns should separate overlap from exact-formulation differences. Populate only after conventional reference verification; the existing novelty audit is the starting point, not a claim of exhaustive worldwide novelty.

---

## Generation rules

1. All plotted/scored values must be read from committed frozen result files or audit artifacts; no hand-transcribed replacement values where machine-readable outputs exist.
2. Plotting scripts may transform data for visualization but may not change model selection, folds, thresholds, calibration budgets, target choice, or scientific scoring.
3. Rockefeller outer outcomes may be visualized but not used to redesign the method.
4. The original protected PINDER holdout remains sealed.
5. Figure captions must preserve the asymmetric conclusion: JUN demonstrates a positive sequence regime; SH3 and Rockefeller demonstrate conservative fallback/protection.
6. The manuscript should describe RA-SACT as a non-parametric regime-adaptive transfer policy, not as a validated ESM-2/GATv2/RFdiffusion architecture.
