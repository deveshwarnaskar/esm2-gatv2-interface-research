# V46 EnvZ inference-design audit — 2026-10-10

**FINAL STATUS: `V46_ENVZ_THREE_CONTEXT_STRESS_TEST_ONLY`. Architecture score: NONE. Novelty claim: NONE. Protected original project final holdout remained SEALED.**

## Purpose

V45 produced a verified, source-derived 1,121-mutation × 3-context EnvZ endpoint matrix using within-reporter WT-centered `mean_on` log10 fluorescence for OmpR, RstA, and CpxR.

V46 defines what statistical evidence a future EnvZ low-shot transfer experiment can and cannot support. It does not score an architecture.

## Central limitation

EnvZ provides only **three biological reporter contexts**. This is fundamentally different from prior checkpoints with many held-out contexts:

- JUN/bZIP: 52 partner contexts;
- ParE3/ParD3: 36 background contexts;
- SH3: 8 partner contexts;
- EnvZ: 3 reporter contexts.

A partner/context-level bootstrap with only three outer observations cannot justify the same population-generalization language used for the larger-context families. Replicating the same three contexts many times in a bootstrap does not create new biological contexts.

## What a valid EnvZ experiment may test

A future frozen EnvZ experiment may use leave-one-context-out evaluation:

1. hold out exactly one of OmpR, RstA, or CpxR;
2. use the other two complete context landscapes as sources;
3. reveal a preregistered small calibration subset from the held-out context;
4. predict/rank the disjoint remainder of that held-out context;
5. repeat for all three held-out contexts.

This is a useful **three-context independent stress test of mutation-response landscape transfer**.

It is not, by itself, a population-level proof that the architecture generalizes to arbitrary new interaction partners.

## Recommended primary reporting

For each held-out context, report on the disjoint evaluation mutations:

- Spearman rank correlation;
- centered RMSE or another preregistered magnitude metric;
- an appropriate top-k overlap / enrichment metric if the calibration/evaluation geometry supports it.

Report the unweighted three-context macro mean, but always show all three context-specific values beside it.

A candidate should not be promoted on a favorable macro average alone if the gain is driven by one context and reverses strongly in the others.

## Paired uncertainty

Two different uncertainty questions must not be conflated.

### 1. Biological-context generalization

There are only three contexts. The honest evidence is the observed three held-out-context effects themselves. Any context-level interval is necessarily extremely low-information and must not be presented as strong evidence for a broad context population.

At minimum report:

- candidate-minus-baseline delta for OmpR;
- candidate-minus-baseline delta for RstA;
- candidate-minus-baseline delta for CpxR;
- number of contexts with positive delta (`0/3` to `3/3`).

### 2. Mutation-set uncertainty within these three contexts

A secondary paired block bootstrap may resample **EnvZ positions**, not individual substitutions, because substitutions at the same physical position are not independent.

The V45 cohort spans the same 60-aa domain. A position-block bootstrap should:

- sample domain-local positions with replacement;
- include all eligible evaluation substitutions belonging to each sampled position;
- preserve candidate/baseline pairing;
- compute the metric difference within each held-out context and then the three-context macro difference;
- use a frozen seed and repeat count.

Such an interval quantifies robustness to the sampled mutation positions **within these specific three contexts**. It must not be described as a confidence interval over unseen biological partners.

## Promotion language

A conservative EnvZ stress-test promotion may require, before scoring:

- positive candidate performance in all three held-out contexts;
- candidate improvement over the primary matched-access baseline in at least `2/3` contexts;
- positive three-context macro delta;
- a position-block paired bootstrap whose lower bound is above zero for the macro delta, if that bootstrap is preregistered before outer scores;
- exact calibration/evaluation disjointness;
- all V45 endpoint integrity checks reproduced;
- no protected final-holdout access.

Even if all of those pass, the correct conclusion is:

> the method survives an independent three-context EnvZ reporter-response stress test.

It is **not**:

> the method has universally replicated across arbitrary protein interaction partners.

## Baseline/access matching

Any future EnvZ candidate must be compared under exactly the same target-label budget. At minimum include:

- zero-target source-context consensus;
- each individual source context as a simple transfer baseline;
- the frozen/simple calibrated source-weighting baseline appropriate to the two-source geometry;
- any proposed sequence-aware or dual-head successor only if all target calibration access is exactly matched.

Because only two source contexts exist in each outer fold, complex high-dimensional source-weighting models are poorly identified. Simpler baselines are especially important here.

## Claim boundary

V46 does not weaken the value of an EnvZ result; it makes the result interpretable. EnvZ contributes a genuinely independent assay system and a large mutation panel, but only three biological contexts. Therefore it is strongest as a **mutation-level robustness / external-context stress test**, while JUN, ParE3/ParD3, and SH3 remain more informative for context-to-context generalization.

## Decision

`V46_ENVZ_THREE_CONTEXT_STRESS_TEST_ONLY`

A future EnvZ result may be used as independent supporting evidence only with the limited claim above. Architecture scoring, calibration-budget selection, endpoint modification, or pass/fail thresholds must be frozen separately before reading outer results.
