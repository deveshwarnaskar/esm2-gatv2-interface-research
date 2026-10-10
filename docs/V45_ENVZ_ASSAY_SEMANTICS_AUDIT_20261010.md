# V45 EnvZ assay-semantics audit — 2026-10-10

**FINAL STATUS: `V45_ENVZ_SYMMETRIC_ENDPOINT_CONDITIONAL`. Architecture score: NONE. Novelty claim: NONE. Protected original project final holdout remained SEALED.**

## Purpose

V43 resolved the EnvZ mutation identities and established an exact 1,121-missense complete-case cohort shared by Dataset S07, S08, and S09. Before any SACT/ACST score is interpreted, V45 asks a narrower prerequisite question:

> What do the released S07/S08/S09 numerical columns actually measure, and can they legitimately be treated as three symmetric partner/context landscapes?

This is a source/claim audit only. No architecture score is read or produced here.

## Source evidence

### Released supplementary CSVs

V40 independently downloaded the PNAS supplementary archive. The relevant released columns are:

- `index`
- `mean_on`
- `mean_off`
- `std_on`
- `std_off`
- `fold_induction`

S07 additionally contains an exported unnamed row-index column, which is not a biological key. V43 established that the explicit biological lookup key is the `index` value mapped through the pinned author repository.

The three assays correspond to the same EnvZ single-substitution library read out through different response-regulator reporters:

- S07: OmpR reporter
- S08: RstA reporter
- S09: CpxR reporter

### Author fitting code

Pinned author repository: `d-ghose/laub`, commit `a78399cb50b44e9432c05757392d110845b579aa`.

The author notebook `normalization and fitting.ipynb` shows that:

1. cells are sorted into fluorescence bins;
2. variant read frequencies are normalized by the fraction of cells collected per bin;
3. Gaussian/bimodal fits are performed on an axis explicitly labelled `log10(GFP)`/`log10(YFP)`;
4. the fitted ON and OFF means are returned as `u_on` and `u_off`;
5. `fold_induction` is computed as `10**(u_on - u_off)`.

Therefore `mean_on` and `mean_off` are fitted log10 reporter-fluorescence locations, while `fold_induction` is the corresponding ON/OFF fluorescence ratio.

### Paper methods / biological interpretation

The PNAS methods state that the Gaussian fit means for each reporter are Dataset S7/S8/S9. For the published noncognate cross-talk analysis, however, +signal fluorescence toward RstA and CpxR is **normalized against increases in fluorescence toward OmpR**. The paper explains that this correction is intended to remove nonspecific mutation effects such as altered expression level or generic kinase activity that increase activity toward all response regulators.

Thus the paper distinguishes two quantities:

1. **raw reporter response**: fitted reporter fluorescence in a specific reporter strain;
2. **interaction-specific cross-talk signal** for RstA/CpxR: noncognate +signal increase corrected by the corresponding OmpR increase.

These are not interchangeable labels.

## Consequence for a symmetric three-context replication

A symmetric leave-one-context-out SACT/ACST experiment over OmpR, RstA, and CpxR cannot use the paper's normalized cross-talk quantity as a common label:

- RstA and CpxR cross-talk labels depend on OmpR measurements;
- OmpR therefore acts as a nuisance/reference channel rather than a symmetric third target under that definition;
- holding OmpR out while constructing an OmpR-normalized target would be logically inconsistent and could create label leakage.

### Endpoint that *is* symmetric

A prospective three-context stress test may use the released `mean_on` values after **within-reporter WT centering**:

`y_context(mutation) = mean_on_context(mutation) - mean_on_context(WT)`

This quantity is available for all three reporters, has a common log10-fluorescence interpretation, preserves mutation ranking within each context, and removes the reporter-specific absolute WT baseline.

However, this endpoint must be described conservatively as:

> **EnvZ mutation-to-reporter-response landscape completion across OmpR/RstA/CpxR contexts.**

It must **not** be described as a clean direct binding-affinity landscape or as the paper's normalized interaction-specific cross-talk score.

## What V45 qualifies and does not qualify

### Qualified

- the 1,121 complete-case mutations from V43 can be joined exactly across S07/S08/S09;
- `mean_on` has a common fitted log10 reporter-fluorescence meaning across the three assays;
- WT-centered `mean_on` is a defensible symmetric endpoint for an independent **context-transfer stress test**;
- ranking metrics such as Spearman are invariant to the within-context WT subtraction, although the subtraction is still required for transparent effect interpretation.

### Not qualified

- raw absolute `mean_on` values as if promoter/reporter baselines were directly comparable biological affinities;
- a symmetric three-way use of the paper's OmpR-normalized RstA/CpxR cross-talk endpoint;
- calling an EnvZ three-reporter result an independent replication of protein-binding affinity prediction without qualification;
- using `fold_induction` as an interchangeable substitute for +signal activity without a separately frozen rationale;
- any architecture claim, because V45 contains no model score.

## Recommendation for the reserved V44 experiment

If V44 proceeds, its scientifically defensible formulation is:

> **complete-case 1,121-mutation EnvZ reporter-context replication using WT-centered `mean_on` as the frozen endpoint.**

The claim should be limited to low-shot completion/transfer of mutation-response landscapes across three paralogous response-regulator reporter contexts. Because only three contexts exist, uncertainty and superiority claims must be interpreted more cautiously than in JUN (52 contexts), SH3 (8), or ParE3/ParD3 (36).

If the goal is instead interaction-specific cross-talk, RstA and CpxR should be treated as the two noncognate endpoints after OmpR correction, and that becomes a different, asymmetric experiment requiring a separate preregistration.

## Decision

`V45_ENVZ_SYMMETRIC_ENDPOINT_CONDITIONAL`

EnvZ is usable as an independent **reporter-context** stress-test family on the V43 1,121 complete-case cohort, provided the symmetric endpoint is prospectively fixed to within-reporter WT-centered `mean_on` and the biological claim is narrowed accordingly. V45 does not establish architecture performance, generalization, or mathematical novelty.
