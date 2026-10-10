# V44 EnvZ complete-case SACT independent replication — FROZEN PROTOCOL — 2026-10-10

**Status:** PREREGISTERED LOCALLY BEFORE ANY V44 OUTER SCORE.  
**Novelty claim:** NONE.  
**Protected original project final holdout:** MUST REMAIN SEALED.

## Question

Does the exact sequence-anchored source-weighting mechanism that strictly improved JUN/bZIP in V36 transfer to an independent homologous interaction-partner system, EnvZ assayed against OmpR, RstA, and CpxR, when compared with the same calibrated-transfer operator with the sequence term disabled?

This is an independent replication/stress test of the V36 sequence-prior mechanism. It is not a new architecture search and must not be retuned after V44 outer scores are observed.

## Public sources and immutable provenance

- Ghose et al., PNAS 2023, DOI `10.1073/pnas.2221163120`, PMCID `PMC10160972`.
- Author repository: `d-ghose/laub`
- Frozen author-repo commit: `a78399cb50b44e9432c05757392d110845b579aa`
- Author index-to-variant map SHA-256: `c4a0a747068b54fbc49a5b238bd6e7358ce246ec71f376d85807ee88b7b508cc`
- Europe PMC supplement ZIP SHA-256: `18c93f43d225e69f873c82cd835dd5ea51a8866dd2b87e5a030f9de9657b5170`
- Dataset S07 / OmpR CSV SHA-256: `6d445ffef97dbff762c16baa868a87073d1ce662a7df4682cf973f6b03a05412`
- Dataset S08 / RstA CSV SHA-256: `60b9f66875a19323bad0d6191f141d4ccc05ecdc33e0af4032a2f12415796912`
- Dataset S09 / CpxR CSV SHA-256: `26ce0e5451bc7456562f2bc58f4b7612aa1fbbe355ba0a0b9cf0edce459fc32f`

## Mutation identity geometry

The frozen author map contains exactly 1 WT EnvZ DHp sequence, 1,140 canonical single missense substitutions, 60 single-stop variants, and zero invalid mapped variants.

V43 found that OmpR/S07 lacks 19 of the 1,140 canonical missense variants while RstA/S08 and CpxR/S09 contain all 1,140.

V44 uses a prospectively frozen complete-case cohort of exactly 1,121 canonical missense mutation identities present in all three S07/S08/S09 datasets. The same 19 OmpR-missing variants are excluded from all three contexts; stops and WT are never evaluation mutations; WT is used only for within-context centering.

WT EnvZ DHp mapping index: `9`.
WT EnvZ DHp sequence: `LADDRTLLMAGVSHDLRTPLTRIRLATEMMSEQDGYLAESINKDIEECNAIIEQFIDYLR`

## Contexts and endpoint

Contexts, in fixed order: OmpR (S07), RstA (S08), CpxR (S09).

Primary endpoint is `mean_on`, the Gaussian-fit mean of the +signal Sort-seq fluorescence distribution in log10 GFP units, transformed symmetrically as:

`y_r(m) = mean_on_r(m) - mean_on_r(WT index 9)`

No fold-induction value and no OmpR-normalized cross-talk visualization transform is used.

## Outer evaluation

Three leave-one-regulator-out folds:
- hold out OmpR; sources = RstA, CpxR
- hold out RstA; sources = OmpR, CpxR
- hold out CpxR; sources = OmpR, RstA

The held regulator contributes only the frozen 12 calibration measurements.

## Calibration budget and deterministic anchor selection

Exactly 12 held-regulator measurements per outer fold.

Anchor mutation identities are selected using SOURCE CONTEXTS ONLY: compute mutation-wise source variance on the two sources, choose the 12 largest, tie breaking by ascending author mapping index. Held-regulator outcomes never influence anchor selection.

Evaluation size is exactly 1,109 mutations per held regulator with zero calibration/evaluation overlap.

## Frozen sequence prior

Each response regulator is represented by the first 120 residues of its canonical E. coli K-12 sequence.

OmpR:
`MQENYKILVVDDDMRLRALLERYLTEQGFQVRSVANAEQMDRLLTRESFHLMVLDLMLPGEDGLSICRRLRSQSNPMPIIMVTAKGEEVDRIVGLEIGADDYIPKPFNPRELLARIRAVL`

RstA:
`MNTIVFVEDDAEVGSLIAAYLAKHDMQVTVEPRGDQAEETILRENPDLVLLDIMLPGKDGMTICRDLRAKWSGPIVLLTSLDSDMNHILALEMGACDYILKTTPPAVLLARLRLHLRQNE`

CpxR:
`MNKILLVDDDRELTSLLKELLEMEGFNVIVAHDGEQALDLLDDSIDLLLLDVMMPKKNGIDTLKALRQTHQTPVIMLTARGSELDRVLGLELGADDYLPKPFNDRELVARIRAILRRSHW`

Distance is exactly V36 normalized Levenshtein:
`dseq(a,b) = Levenshtein(a,b) / max(len(a),len(b))`

Frozen distances:
- OmpR–RstA = 77/120 = 0.6416666666666667
- OmpR–CpxR = 63/120 = 0.525
- RstA–CpxR = 76/120 = 0.6333333333333333

These values are frozen even though they do not reproduce known phylogenetic ordering. They must not be changed after scoring.

## Exact V36 SACT operator

For held regulator h, source regulator s, anchor set A:
`cal_mse_s = mean_{m in A} (y_s(m) - y_h(m))^2`

Frozen hyperparameters transferred from V36 without EnvZ tuning:
- `tau = 10.0`
- `beta = 4.0`

Source weight:
`w_s = softmax_s(-cal_mse_s / 10.0 - 4.0 * dseq(h,s))`

Prediction:
`yhat_h(m) = sum_s w_s * y_s(m)`

## Matched controls

1. SACT-beta0: same operator, anchors, budget and tau, but sequence term disabled: `w_s = softmax_s(-cal_mse_s / 10.0)`.
2. CONSENSUS: zero-target source mean.

No hyperparameter selection is permitted on V44 outer data.

## Frozen metrics

Primary: held-regulator Spearman over 1,109 evaluation mutations and macro mean over three regulators.
Secondary: centered RMSE and top-50 overlap.

## Uncertainty

Position-cluster bootstrap:
- cluster = one of 60 EnvZ DHp positions
- 20,000 repeats
- seed `20261010`
- sample 60 positions with replacement
- include all available evaluation substitutions from each sampled position preserving multiplicity
- compute held-regulator Spearman, macro, and paired `SACT - SACT-beta0` macro difference.

## Strict promotion gate

V44 is a strict sequence-prior replication PASS only if ALL are true:
1. SACT macro-Spearman bootstrap 95% lower bound > 0.
2. Paired `SACT - SACT-beta0` macro-Spearman bootstrap 95% lower bound > 0.
3. SACT beats SACT-beta0 on at least 2 of 3 held regulators.
4. Exactly 1,121 shared canonical missense identities are used.
5. Exactly 12 calibration and 1,109 disjoint evaluation mutations per held regulator.
6. Source hashes and mutation mapping integrity match frozen values.
7. Frozen 120-aa sequence identities/distances match this document.
8. Original protected project final holdout remains SEALED.

If any criterion fails, V44 is a formal replication FAIL. Do not alter sequence segment, tau, beta, endpoint, complete-case cohort, anchor rule, bootstrap or gate after scoring.

## Interpretation boundary

PASS supports only that sequence-informed low-shot transfer survives an independent three-context EnvZ reporter-response stress test. It does not establish arbitrary-partner generalization or worldwide mathematical novelty.

FAIL keeps V36 SACT as a JUN/bZIP-specific strict positive and strengthens the conclusion that the robust general core is experimental low-shot calibrated transfer, with sequence priors only family/regime-specific.

No V44 result may be used to reopen or retune V36, V37, V38, or V39.
