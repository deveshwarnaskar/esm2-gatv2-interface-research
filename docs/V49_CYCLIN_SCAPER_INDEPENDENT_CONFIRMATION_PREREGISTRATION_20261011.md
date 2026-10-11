# V49 RA-SACT independent cyclin/SCAPER confirmation preregistration — 2026-10-11

**STATUS: FROZEN BEFORE OPENING SUPPLEMENTARY DATA 4 OR COMPUTING ANY SCAPER/B3 OUTER SCORE.**

This is a new evidence-closure cycle after the separately preserved KRAS qualification abort. It evaluates the already-frozen V49 RA-SACT policy on a non-sensitive human protein-interaction dataset. It does not authorize V50 or any scientific retuning.

## 1. Public dataset

Primary source: Örd et al., 2025, *High-throughput investigation of cyclin docking interactions reveals the complexity of motif binding determinants*, Nature Communications 16:7622, DOI `10.1038/s41467-025-62765-z`.

Data archive: Mendeley Data version 4, DOI `10.17632/bs54ny7ns2.4`.

Frozen outcome table: **Supplementary Data 4**, described by the authors as median SIMBA scores and p-values for mutational-scanning SIMBA experiments.

The publication states that mutational-scanning libraries were screened against 11 human cyclins:

`D1, D2, D3, E1, E2, A1, A2, B1, B2, B3, F`.

The assay used 13-mer peptide backgrounds with saturation mutagenesis over either the full 13-mer or central 11-mer and measured the same pooled mutant libraries across the cyclin contexts.

## 2. Untouched-family audit

Before this freeze, repository commit search for `cyclin` and `SIMBA` returned no prior commits. This family is therefore treated as not previously scored in the V49 project history unless a later repository audit demonstrates otherwise.

If prior project scoring of this exact Örd/SIMBA mutational dataset is discovered before outer scoring, abort and record the conflict.

## 3. Deterministic mutable-background selection

To avoid choosing a peptide because of its measured score, restrict the candidate pool to the three DMS peptide backgrounds for which the same paper deposited peptide-bound structural models in its Data Availability statement:

- `GMNC`
- `SAMHD1`
- `SCAPER`

Choose the lexicographically smallest SHA-256 of the exact UTF-8 label:

- `GMNC` -> `73c678353de71cc11a22ffed3387f88d33cc09ecf46115df17ec94140f3aed96`
- `SAMHD1` -> `4ea2a450777829e1aa013ebebfb49002139246f59f6da7eac861d0c1b541d58b`
- `SCAPER` -> `05db52180ff4f1376d15383be9c9f3e7eb6dd231d85b6cc8fbb79621e120a3c0`

Therefore the frozen mutable background is **SCAPER**.

No alternative peptide may be substituted after Supplementary Data 4 is opened in this cycle.

## 4. Deterministic target selection

Compute SHA-256 of each exact UTF-8 cyclin label. Frozen digests:

- `D1` -> `33a123e5d474e8f3495a7c304f17184276715204ccb2887317f37bcb216b4681`
- `D2` -> `2265f5336d7b6037b5b75ace727a6c482c37ae963dad3bd8eff402314e8548ab`
- `D3` -> `bed7abeac56e560a96b7fef4c846a691fe3deb2e4d1e5bbf1085b8d9e2c6e934`
- `E1` -> `22249aa61fd2594e50910aa574afbb977f9df8f7377e6f02e19c72245d899ad8`
- `E2` -> `713a5bb2d170c8684937ab1dd0311be88e0d95fbd9b253333965841517794f64`
- `A1` -> `16a36e86f6fed5d465ff332511a0ce1a863b55d364b25a7cdaa25db19abf9648`
- `A2` -> `c8361f9b468e68c86da024270e0949ce139cb704b8d7cce586681b99f3a7ea56`
- `B1` -> `5b950e77941d01cdf246d00b1ece546bc95234b77d98b44c9187e2733afa696a`
- `B2` -> `abdbc2b5cc2c7a519b72bf7a164c58ebf892ab0c2df6468213705cc2f0da8561`
- `B3` -> `0cd20d37dbaa799d1d2f6f04adbab0b9e958b083f38e06512cdefadd20863f98`
- `F` -> `f67ab10ad4e4c53121b6a5fe4da9c10ddee905b978d3788d2723d7bfacbe28a9`

The lexicographically smallest digest is **B3**. B3 is the only outer target. The other ten cyclins are sources.

Frozen matrix order:

`A1, A2, B1, B2, D1, D2, D3, E1, E2, F, B3`.

## 5. Partner sequence representation

For each cyclin context use the canonical full-length human UniProt amino-acid sequence for the corresponding cyclin gene:

- D1 / CCND1
- D2 / CCND2
- D3 / CCND3
- E1 / CCNE1
- E2 / CCNE2
- A1 / CCNA1
- A2 / CCNA2
- B1 / CCNB1
- B2 / CCNB2
- B3 / CCNB3
- F / CCNF

Fetch sequences from the UniProt REST API at runtime and record accession, sequence length and SHA-256. Use only canonical sequences; abort on ambiguity or missing sequence.

This representation is intentionally outcome-independent. It is not claimed to reproduce the paper's truncated yeast cyclin constructs exactly. That mismatch must be reported as a limitation rather than repaired after scoring.

V49 sequence distance remains normalized unit-cost Levenshtein distance. No learned embedding may be substituted.

## 6. Qualification rules

After the freeze, open Supplementary Data 4 and identify rows belonging to the SCAPER saturation-mutagenesis background.

Qualification passes only if:

1. the exact same SCAPER single-substitution variant identities are represented across at least 10 of the 11 cyclin contexts and B3 specifically;
2. the exact finite intersection across all 11 contexts contains at least **180** unique single amino-acid substitutions;
3. at least 10 source contexts remain after target selection;
4. the data contain a single quantitative median SIMBA score per variant/context suitable for ranking;
5. target calibration and evaluation sets can be disjoint;
6. all 11 canonical partner sequences are resolved;
7. no prior project use of this exact dataset is discovered;
8. the original protected PINDER holdout remains sealed.

If any condition fails, record `CYCLIN_SCAPER_CONFIRMATION_ABORT_INTEGRITY`. Do not lower `180`, switch peptide background, switch target, or substitute another score field in this cycle.

## 7. Mutation matrix

Construct matrix `Y[11 contexts, M shared SCAPER substitutions]` from the exact all-context finite intersection.

Mutation keys must be canonical single substitutions relative to the SCAPER parent peptide and sorted deterministically by `(position, reference_aa, alternate_aa)`.

No imputation is allowed.

## 8. Calibration panel

Calibration budget is frozen to **12 variants**, matching the validated JUN low-shot budget.

Using only the ten source contexts:

1. compute the source mean for every shared mutation feature;
2. compute residual variance across sources;
3. sort by descending variance, breaking exact ties by feature index;
4. choose the first 12 mutation features as B3 calibration variants;
5. all other shared mutations are the B3 evaluation set.

No B3 score may influence anchor selection.

## 9. Frozen V49 operators

Use the exact existing V49 implementation without modifying scientific choices.

ACST candidate family:

- consensus;
- nearest calibrated source;
- KNN `k in {2,3,5,10}`;
- softmax calibration scale `{0.1,1,10,100}`;
- full ridge `lambda in {0.01,0.1,1,10,100}`.

SACT grid:

- `tau in {0.1,1,10,100}`;
- `beta in {0,0.5,1,2,4,8,16}`.

Source-only reliability gate:

- sequence distance: normalized Levenshtein;
- landscape distance: `1 - Spearman`;
- statistic: Spearman correlation of distance upper triangles;
- one-sided Mantel permutation test;
- `5,000` permutations;
- seed `20261010`;
- eligible iff `rho > 0` and `p_one_sided < 0.05`.

If gate ineligible, return ACST exactly. If eligible, use SACT only if its source-only leave-one-context-out inner Spearman is strictly greater than ACST; ties return ACST.

## 10. Target scoring

After all source-only choices and 12 anchors are fixed, expose B3 calibration values and score the disjoint B3 evaluation variants.

Primary metric: Spearman rank correlation.

Secondary metrics:

- centered RMSE;
- top-10 overlap.

Uncertainty: 20,000 bootstrap replicates over mutation features, seed `20261011`. Because the mutable object is a short peptide and multiple substitutions occur at the same residue position, also report a 20,000-replicate residue-position block bootstrap as a sensitivity interval. The position-block interval is the conservative manuscript interval if the two differ materially.

If RA-SACT differs from ACST, report paired intervals for the Spearman difference using identical resamples.

## 11. Interpretation

Any integrity-valid outcome is preserved regardless of sign.

- sequence branch selected + positive matched gain: independent support for the positive branch;
- gate eligible but ACST selected: conservative expert-selection evidence;
- gate ineligible + exact ACST equality: independent fallback/protection evidence;
- poor outer score: negative evidence, preserved without retuning.

Because the mutable object is a 13-mer docking peptide rather than a full folded protein, even a successful result is described as **orthogonal motif-level independent confirmation**, not as identical-domain replication.

## 12. Stop rule

After Supplementary Data 4 is opened, do not change SCAPER, B3, the 180-variant threshold, source order, partner representation, calibration budget, anchors, candidate grids, gate, seeds, metrics, or bootstrap definitions based on the observed scores.

V49 remains frozen. The original protected PINDER holdout remains sealed.
