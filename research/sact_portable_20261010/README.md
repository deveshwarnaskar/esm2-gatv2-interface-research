# Portable SACT research architecture

**Implementation ready. Mathematical novelty: NONE. De-novo binder-success validation: NOT ESTABLISHED.**

This is the existing raw-calibration sequence-anchored sibling-transfer estimator in an installable, NumPy-only package. It predicts a new partner/context's mutation-score landscape from complete measured sibling landscapes and a small target calibration panel. An explicit optional probability interface couples the predictions to a supplied normalized 20-amino-acid prior. That interface is standard exponential tilting, not a newly discovered mechanism or a validated improvement in binder design.

## Install and run

With the downloaded ZIP, extract it, open the `sact_research_package` folder in a terminal, and use Python 3.10 or newer:

```bash
python -m pip install .
sact-transfer --input examples/input.json --output my_sact_example.json
```

With a repository checkout, run from the repository root:

```bash
python -m pip install ./research/sact_portable_20261010
sact-transfer --input research/sact_portable_20261010/examples/input.json --output my_sact_example.json
```

The example contains artificial arrays. It demonstrates data flow and normalization only. The command refuses to overwrite an existing output; choose a fresh filename for each run. The package depends on NumPy and does not import Torch, ESM, structure predictors, or any dataset. No account, paid API, GPU or pretrained weights are needed to run this example.

A built wheel is provided in `dist/`. Install it with:

```bash
python -m pip install research/sact_portable_20261010/dist/sact_transfer_research-0.1.0-py3-none-any.whl
```

## Exact mathematical architecture

For source sibling s, calibration set C, target support y and normalized sequence distance D:

\[
d_s=|C|^{-1}\sum_{m\in C}(Y_{sm}-y_m)^2,\qquad
w_s=\frac{\exp(-d_s/\tau-\beta D_s)}{\sum_t\exp(-d_t/\tau-\beta D_t)},\qquad
\widehat y_m=\sum_s w_sY_{sm}.
\]

The support mismatch is raw MSE, including mean differences; it is the exact V36 operator. Tau must be positive and beta nonnegative. They are explicit inputs chosen through training-only validation or fixed before a new test; the CLI never selects them from query outcomes. The copied operator is byte-identical to the independently tested implementation at commit `10751f2e7ef9221c516029962d4b217b6f5f22bc`. `SOURCE_MANIFEST.json` pins its origin and SHA256.

For a provided position-specific prior P0 and all 20 explicitly anchored effect scores:

\[
P_i(a)=\frac{P_{0,i}(a)\exp(\gamma\widehat y_i(a))}
{\sum_{b\in\mathcal A}P_{0,i}(b)\exp(\gamma\widehat y_i(b))},\quad
\mathcal A=\{A,C,D,E,F,G,H,I,K,L,M,N,P,Q,R,S,T,V,W,Y\}.
\]

Gamma is explicit, finite and nonnegative. Gamma=0 returns the supplied prior exactly. Zero prior probabilities stay zero. Adding a constant to every score at one position leaves its distribution unchanged. The implementation uses stable logits.

This is generic score-based guidance. A correctly normalized probability vector alone does not establish improved physical binding, sequence validity, novelty or de-novo success. Existing 19-non-WT benchmark metrics do not validate this 20-AA interface.

```mermaid
flowchart TD
  S["Complete sibling score tables"] --> W["Raw calibration and sequence weighting"]
  C["Target calibration values"] --> W
  D["Partner sequence distances"] --> W
  W --> Y["Weighted score landscape"]
  Y --> Q["Standard probability tilt"]
  P["Supplied 20-AA prior"] --> Q
  Q --> O["Normalized 20-AA probabilities"]
```

## Input contract

`examples/input.json` is the exact schema. All fields are required; extra fields are rejected.

| Field | Requirement |
|---|---|
| `schema_version` | 1 |
| `amino_acid_order` | exactly `ACDEFGHIKLMNPQRSTVWY` |
| `wild_type_amino_acids` | one canonical WT annotation per position |
| `score_semantics` | explicit common experimental score interpretation and preprocessing |
| `sibling_landscapes` | finite array `(siblings, positions, 20)`; every WT entry supplied explicitly |
| `calibration_indices` | unique integers indexing the flattened position-by-AA table |
| `target_calibration` | target values for only those calibration indices |
| `sequence_distances` | one finite number in [0,1] per sibling |
| `tau`, `beta` | frozen positive/nonnegative transfer parameters |
| `prior` | nonnegative `(positions,20)` table, every row sums to one |
| `strength` | frozen nonnegative gamma for probability tilt |

Flat index = `position_index * 20 + amino_acid_index`; indices are zero-based. Target query outcomes are not accepted. No WT score, missing alternative, affinity unit or amino-acid order is inferred. For WT-centered effects, a zero WT anchor must be explicitly supported by the caller's score definition/preprocessing; the package does not fabricate it from a 19-entry table. Cross-source units and normalization must be comparable. The output retains the declared score semantics and records parameters and access counts.

The reusable score-only API remains available for landscapes with any mutation-column geometry:

```python
from sact_transfer import transfer_landscape
scores, weights = transfer_landscape(
    [[1., 2., 3.], [1., 3., 10.]],
    [0, 1], [1., 2.], [0., 0.5], tau=1., beta=4.,
)
```

## Model selection and evidence

The portable CLI is inference only. Original training-only selection and SH3 reproduction are in `research/exact_sact_sh3_20261010/run.py` and its frozen report. Preserve calibration/query disjointness. With three total partners, nested outer-plus-inner partner validation leaves one source sibling, whose softmax weight is always 1: tau/beta cannot be identified that way. ON/OFF conditions cannot be relabeled as independent partners.

| Evidence | Primary paired effect, 95% CI | Interpretation |
|---|---|---|
| JUN sequence vs matched raw-MSE/no-sequence control | +0.018094 [0.012327, 0.024028] | Retrospective controlled positive; 40/52 partner wins |
| SH3 sequence vs matched raw-MSE/no-sequence control | -0.000962 [-0.004694, 0.001307] | Strict sequence increment FAIL |
| SH3 SACT vs strong original simple selector | +0.003441 [-0.002632, 0.009092] | Strict superiority FAIL |
| Hsp90 ACST vs standard SVD completion | -0.002272 [-0.008556, 0.001833] | Distinction FAIL; growth-context endpoint |

These intervals concern the original score estimators, not this newly implemented probability interface. The JUN analysis is retrospective, SH3 reuses development data and independently pinned sequence metadata, and Hsp90 contexts are environmental rather than binding partners. Source-identical SH3 metadata recovery remains blocked in the historical report. All older failures remain preserved.

Nearest/KNN/softmax weighting are standard neighborhood collaborative filtering; ridge is linear stacking; full-span SVD fold-in is equivalent to source ridge under an orthogonal reparameterization. The sequence term is a source-similarity prior. V29 and V47 leave operator novelty at NONE. The supplied GATv2 and ESM-2 papers establish existing neural primitives; adding their names does not establish a new mechanism, and neither model is newly trained in this release.

## Verification and scientific status

Read `VALIDATION.json` and `MODEL_CARD.md`. Engineering checks cover original-operator identity, support-only access, explicit 20-AA geometry, odds/gauge invariants, zero-strength prior preservation, numerical stability, and overwrite protection. A built wheel was installed and executed in an isolated NumPy-only environment. Full repository tests also passed.

The final protected holdout stays sealed. This release is a complete runnable research component and integration interface. It is not a completed experimental validation of a novel de-novo binder architecture. No new architecture search or performance gate was substituted for the failed historical gates.
