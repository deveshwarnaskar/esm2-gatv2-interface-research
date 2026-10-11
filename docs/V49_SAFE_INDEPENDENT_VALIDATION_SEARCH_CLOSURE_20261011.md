# V49 RA-SACT — safe independent-validation search closure — 2026-10-11

## Final status

**Bounded safe validation search: CLOSED. Final manuscript decision remains `A — PUBLICATION-CANDIDATE` under the narrow claim boundary.**

This closure reconciles the prospectively frozen cyclin/SCAPER confirmation already present on the publication branch with later stricter qualification attempts. It does not authorize V50, change V49, or open the protected original holdout.

## 1. Integrity-valid independent evidence already obtained

The cyclin/SCAPER confirmation was preregistered at commit `8a29a2a2ae8802985e7499faa6e92acf0f8a43e0` before Supplementary Data 4 was opened or any B3 outer score was computed.

Its representation rule explicitly froze **canonical full-length human UniProt cyclin sequences** for D1, D2, D3, E1, E2, A1, A2, B1, B2, B3 and F, and explicitly stated that these were not claimed to reproduce the truncated assay constructs exactly. Therefore the later discovery/confirmation that the yeast assay constructs were truncated and interface-mutated is a **predeclared representation limitation**, not a post-score protocol violation.

Successful one-shot workflow: `38139315394`.

Independent SCAPER/B3 result:

- `245` complete all-context single substitutions;
- `12` source-selected calibration variants, `233` disjoint evaluation variants;
- source-only gate `rho=0.07379101394936206`, one-sided `p=0.2881423715256949`, ineligible;
- RA-SACT = ACST exactly at Spearman `0.8579108844`;
- rejected always-available SACT expert `0.7843338153`;
- conservative residue-position block 95% CI for RA-SACT `[0.7009344892,0.9147948672]`;
- no post-score tuning;
- protected original holdout remained sealed.

Interpretation: this is an integrity-valid, non-sensitive, prospectively frozen **orthogonal motif-level fallback/protection confirmation**. It is not a second positive sequence-gain example and not an exact full-protein/assay-construct replication.

## 2. Retrospective KRAS stress test

A separate frozen V49 application to the corrected Weng et al. KRAS six-partner cohort completed successfully on branch `research/v49-kras-retrospective-gpt56-20261011`, workflow `38141108831`.

- RA-SACT macro Spearman `0.7301910344`;
- ACST macro Spearman `0.7301910344`;
- gate eligible `0/6`;
- sequence selected `0/6`;
- exact ACST fallback `6/6`;
- always-on SACT `0.7319669789`;
- always-on SACT minus ACST `+0.0017759445`, 95% CI `[-0.0114790499,+0.0134739205]`.

KRAS strengthens the cross-family fallback story but was already present in earlier project history, so it is **retrospective evidence**, not pristine untouched validation.

## 3. BindingGYM qualification

BindingGYM failed the prospectively frozen metadata/geometry qualification before outcome scoring because no eligible family satisfied the required same-mutable-reference multi-context geometry. The criterion was not relaxed and no outer result was promoted.

## 4. ATGL stricter qualification

A later untouched full-protein candidate, ATGL/PNPLA2 against five regulators, was frozen before score access on branch `research/v49-atgl-outcome-blind-gpt56-20261011`.

The released combined interaction profiles are codon-resolution, with multiple synonymous codons representing one amino-acid substitution. The frozen contract required an author-defined single-amino-acid scalar and prohibited inventing a codon aggregation rule after access. Therefore qualification terminated as:

`ATGL_QUALIFICATION_FAIL_AMINO_ACID_SCORE_NOT_AUTHOR_DEFINED`

No V49 target score was run.

## 5. Cyclin exact-construct stricter follow-up

After the already-valid SCAPER/B3 confirmation, a **new stricter validation cycle** was frozen on branch `research/v49-cyclin-outcome-blind-gpt56-20261011`. Unlike the earlier preregistration, this cycle required exact assay-construct sequences rather than canonical full-length sequences.

Landscape qualification itself passed strongly:

- 26 DMS parent groups satisfied the frozen `>=100` complete-variant rule;
- deterministic pre-outcome hashing selected the TP53 parent;
- selected parent had `245` complete variants across all 11 cyclins;
- protected target remained B3;
- parent selection used metadata/non-missingness only, not score magnitude.

However, the publication states that assay cyclins had N/C truncations and CDK-interface mutations. The historical Mendeley v3 package describes a plasmid table, but its anonymous file API returned HTTP `401`; final published supplementary numbering does not expose a reproducibly downloadable complete exact-construct sequence table. Substituting canonical UniProt sequences was forbidden by this stricter freeze.

Therefore the stricter cycle terminated **before B3 scoring** as:

`CYCLIN_QUALIFICATION_FAIL_EXACT_ASSAY_CONSTRUCT_SEQUENCES_UNAVAILABLE`

This stricter failure does **not** retroactively invalidate the earlier SCAPER/B3 confirmation, because that earlier preregistration explicitly froze canonical full-length sequences and declared the construct mismatch as a limitation before score access.

## 6. Evidence hierarchy after closure

1. **JUN/bZIP:** positive sequence-aware branch, statistically supported matched gain.
2. **MYO3 SH3:** internal negative-transfer regime; exact fallback protects against significantly worse always-on sequence transfer.
3. **Cyclin/SCAPER:** prospective non-sensitive independent motif-level fallback/protection confirmation under its preregistered canonical-sequence representation.
4. **KRAS:** retrospective third-family fallback/protection stress test.
5. **BindingGYM / ATGL / exact-construct cyclin cycles:** clean qualification failures preserved as negative/integrity evidence; no thresholds were relaxed and no unfavorable score was hidden.

## 7. Final publication decision

**A — PUBLICATION-CANDIDATE.**

This status means the package is strong enough to draft/submit under the narrow formulation/policy claim. It does not mean worldwide novelty is proven, acceptance is guaranteed, or full-protein generality is established.

The defensible claim is that RA-SACT studies a low-shot sibling-context landscape-completion regime and uses a source-only reliability decision to admit sequence-aware transfer only when supported, otherwise returning the matched experimental-only predictor exactly.

The manuscript must continue to state that:

- generic few-shot learning, DMS transfer, sequence similarity, collaborative filtering, gating/MoE, target-aware source selection and negative-transfer avoidance are prior art;
- positive sequence-aware evidence is currently concentrated in JUN/bZIP;
- independent cyclin/SCAPER evidence confirms the fallback/protection behavior, not a second sequence-aware gain;
- the independent confirmation is motif-level and uses preregistered canonical full-length partner sequences rather than exact assay constructs;
- a future matched full-protein family with exact partner constructs would strengthen generality but is not required to keep the current **publication-candidate** label.

## 8. Stop rule

Do not create V50 from this closure. Do not reopen completed qualification failures by weakening their rules. Remaining work is manuscript polish, human/domain-expert literature review, venue formatting, figure/table finalization and release/tagging of the submission snapshot.
