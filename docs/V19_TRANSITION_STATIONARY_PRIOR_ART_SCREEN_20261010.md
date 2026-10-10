# V19 transition-stationary successor — rapid exact-mechanism prior-art screen — 2026-10-10

**Status: NO NOVELTY CLAIM. This is a rapid collision screen, not a patent-style or exhaustive literature review.**

## Exact conjunction under test

The candidate is not “Markov chains for protein design” and not “stationary amino-acid distributions.” The narrow conjunction is:

1. a frozen target-independent inverse-folding prior `P0(a|B)`;
2. a target-conditioned neural ordered substitution score `q(w->m|B,T)`;
3. row transition probabilities `K(m|w)=softmax_m(log P0(m|B)+q(w->m|B,T))`;
4. the unique stationary distribution `pi=pi K` used **directly as the normalized 20-AA design head**;
5. experimentally measured same-mutation/different-target supervision applied through `log pi(m)-log pi(w)` and target-choice loss;
6. no detached mutation-effect predictor or post-hoc reward allowed to carry the target signal.

## Strong broad collisions found

- Classical and evolutionary protein models have long used amino-acid substitution processes, detailed balance and stationary amino-acid distributions. These make “stationary amino-acid distribution” non-novel by itself.
- Protein design has long used MCMC/Markov-chain search over sequences. This makes “Markov chain protein design” non-novel.
- Modern generative protein models such as MultiFlow use continuous-time Markov chains over amino-acid states during sequence/structure generation. This makes “amino-acid CTMC generation” non-novel.
- Inverse-folding likelihood ratios are already used for zero-shot mutation-effect prediction; experimentally supervised mutation-effect models and target-aware inverse folding also already exist.
- MutAtlas (ICML 2026) explicitly studies mutation-preference representations from physics, PLM and inverse-folding sources and performs mutation-preference distillation. Generic mutation-preference distillation is therefore not a novelty claim.
- Protein evolutionary work has constructed mutation/substitution dynamics to yield prescribed stationary sequence or amino-acid distributions. A stationary distribution derived from mutation dynamics is therefore not novel in isolation.

Representative sources screened include: `Basing population genetic inferences and models of molecular evolution upon desired stationary distributions of DNA or protein sequences` (2008); `A protein evolution model with independent sites that reproduces site-specific amino acid distributions from the PDB` (2006); `Structure-based Protein Design with Deep Learning` (review); MultiFlow; `MutAtlas: A PDB-Wide Energy-Guided Atlas of Protein Mutation Effects` (ICML 2026); and recent inverse-folding mutation-effect benchmarks.

## Exact-match result of the rapid screen

The rapid search did **not** locate a paper/codebase whose stated design mechanism matches all six clauses above, especially the combination of a target-conditioned ordered-mutation neural kernel, a frozen inverse-folding base measure, stationary-distribution conversion into the design logits themselves, and cross-target experimental mutation supervision that is forced through those stationary log-odds.

That absence is only **conditional evidence**, not proof of novelty. Search terminology in adjacent literatures differs substantially (`substitution model`, `mutation-selection model`, `Markov kernel`, `stationary distribution`, `inverse folding`, `preference alignment`, `mutation effect`, `binder specificity`). A full-text/code audit is still required before manuscript novelty language.

## Current novelty posture

- Broad concept novelty: **NO**.
- Exact conjunction collision found in this rapid screen: **NO MATCH FOUND**.
- Historical novelty established: **NO**.
- Worth a bounded mechanism test: **YES**, because it directly addresses the measured V19 scalar-vs-integrable gap rather than adding an unrelated module.
