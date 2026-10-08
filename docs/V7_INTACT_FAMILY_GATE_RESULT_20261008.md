# V7 IntAct same-study sign-reversal family gate result — 2026-10-08

**Status: `V7_INTACT_FAMILY_GATE_PASS`. Score-blind family eligibility only. Novelty claim: NONE. Fixed-backbone architecture training: NOT YET AUTHORIZED.**

This executes the thresholds frozen in `docs/V7_INTACT_FAMILY_GATE_FREEZE_20261008.md` before family-screen outcomes were known. PR #5, PR #6, all negative evidence, historical validation data and the original final holdout remain untouched.

## Frozen sequence resolution

The 157 same-mutation + same-publication opposite-partner cases were screened under the predeclared first-pass rule requiring directly resolvable UniProtKB identifiers. UniProt sequence resolution requested 548 accessions and resolved 544. Four source identifiers were unresolved in this pass: `A0A8C0SR93`, `P13501-PRO_0000005175`, `P62158`, and `P68198`.

The resulting sequence payload is `results/v7_intact_family_screen_20261008/uniprot_sequences.json`, SHA256 `0a20e46d93b67d66b4eeaf97795ae72901b2ca8a199790ba7631941c1b33d50d`.

## Frozen protected-history screen result

The screen reused the V6 BLOSUM62 whole-chain/domain thresholds exactly. It made **1,189,625 candidate-anchor checks** against **3,875 unique protected anchor sequences**, with **500,631 local alignments** after the frozen length-ratio prefilter. No model scores were read.

Counts:

- source same-study sign-reversal cases: **157**
- fully resolved all-UniProt cases: **126**
- cases excluded by the frozen identifier/resolution rule: **31**
- distinct resolved accessions needed by the 126 cases: **307**
- anchor-clean accessions: **267**
- anchor-tainted accessions: **40**
- generated increase-vs-decrease sign-reversal units: **526**
- anchor-clean sign-reversal units: **167**
- anchor-clean unique mutation/publication cases: **87**
- clean mutated proteins: **59**
- clean mutated-protein family components: **57**
- clean partner proteins: **151**
- clean partner family components: **124**
- joint data-connected components after linking mutation and partner families: **41**

Result hashes:

- `summary.json`: `07e72319fb3f2d5fb901e244524793e668ff5d4628925ba065d29ccb78fb21c6`
- `screen.json`: `91c2cf8f812b6d0c8a9bd44e2bb2fb1ba69f817ed56caf4ae5c57d3b9f8290fa`

## Predeclared gate evaluation

All four conditions pass without threshold changes:

1. required >=8 clean mutated-protein family components; observed **57** — PASS;
2. required >=12 clean partner family components; observed **124** — PASS;
3. required >=20 clean mutation/publication cases; observed **87** — PASS;
4. required a family-disjoint confirmation reserve containing >=3 mutated-protein families and >=4 partner families while retaining >=5 and >=8 respectively for development/training; the connected-component dynamic-programming check found such a split **feasible** — PASS.

## Scientific interpretation

This is the first route in the project that clears a predeclared family-separated data gate for an experimentally annotated **same mutation / different partner** interaction-specific signal. It materially improves the research position compared with the failed V6 antibody-only paired screen.

It does **not** prove a novel architecture. IntAct labels are heterogeneous qualitative interaction effects rather than a common affinity scale, and the family gate certifies sequence-family independence only. MIPPI, PLM-interact, the JUN/bZIP specificity study, PPIFormer/DSSA-PPI, SynFit and Odin-Multi already occupy much of the broad partner-specific mutation and multistate sequence-design space.

The earlier absolute `P0 + quality + target residual` architecture remains rejected as the final novelty claim. The new data permits a more stringent next experiment, but it does not make an old architecture new.

## Next highest-value gate

Freeze and execute a **paired structure-provenance gate** for the 87 clean mutation/publication cases before implementing the conditional target-switch architecture. The gate must determine, without model-based case selection, whether the same mutated protein can be represented in credible complex structures with both the increasing and decreasing partners while preserving family separation.

Only after adequate paired structural coverage and the exact target-switch prior-art audit both pass should the project freeze an architecture and matched ablations.
