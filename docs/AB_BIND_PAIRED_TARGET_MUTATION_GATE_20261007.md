# AB-Bind paired-target mutation source gate — frozen 2026-10-07

[Official source repository](https://github.com/sarahsirin/AB-Bind-Database) pinned at `f5af13df80000ad9e438a6ccf1147bd5f9d55dba`; source `AB-Bind_experimental_data.csv` blob `44fc72e8f8f859686baeb76142e31c9429da25d5` (129,633 bytes). The [source paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC4815335/) reports 1,101 mutant entries over 32 complexes. We inspected only CSV headers, PDB/partner names, assay name and mutation strings for this gate; **no individual experimental ΔΔG values or model scores were analyzed**. The repository ships WT PDBs and its source CSV; structure/chain mapping is still unverified. The two `HM_` prefixed target contexts may be homology models rather than independently solved complex structures; record provenance explicitly and do not pool them with the 3BDY/3BE1 experimental PDB pair until checked. This is a new external source, not PR #5/#6 validation or final holdout.

## Metadata-only pairing result

Among the 1,101 rows, 303 single-mutation strings map to H/L antibody chain labels across 15 PDB names, before verifying chain identity, unique mutants, coordinates, overlap and quality. Several PDBs share antibody, target, or assay family, so 15 PDBs are **not** 15 independent families. The exact same antibody mutation string appears in three source PDB pairs with different target contexts:

| Antibody / target contexts | PDB pair | Exact H/L single-mutant keys shared | Assay metadata |
| --- | --- | ---: | --- |
| bH1 / VEGF versus HER2 | 3BDY / 3BE1 | 34 | Phage ELISA |
| CR1 / BoNT/A1 versus BoNT/A2 | 2NYY / HM_2NYY | 9 | KinExA |
| E2 / MT-SP1 versus Epithin | 3BN9 / HM_3BN9 | 8 | Enzymatic 2 |

The candidate total is **51 paired mutation keys in three binder systems**, not 50 families. These are potentially useful double-difference controls, but the target pairs and assay context differ; one cannot automatically subtract heterogeneous values as an intrinsic affinity cycle. Any published original/protein-quality controls, numerical censoring, exact source coordinate identity and protected-family overlap must be verified before outcome evaluation.

## Frozen evaluation path, no model selection

1. Resolve wild-type chain identities and residue keys using source WT PDBs; require the original residue at every mutation site on the corresponding binder chain in both complex structures, align binder N/CA/C/O and compare target-relative poses. Keep all failed keys/reasons, never silently remap an insertion or swap partners.
2. Validate both rows' assay method, units/sign of ΔΔG, target identity, temperature/pH and source reference per key. Report missing/censored, out-of-range and replicated measurements separately; do not pool raw ELISA, KinExA and enzymatic values as equal physical affinity. Confirm mutation-induced protein quality with independent data if available, else label it unmeasured.
3. Use only the 51 prospective keys above for a descriptive, family-wise paired-target analysis after geometry/assay gating. Require an exact mutation and structure/assay match; no post hoc favorable subset. The measured interaction contrast is `ΔΔG(mut,target1) − ΔΔG(mut,target2)` with sign clarified from source. It is standard double-difference reasoning, not novel mathematics.
4. On identical mutation positions and input information, compare **frozen official binder-only ProteinMPNN**, official full-complex ProteinMPNN separately under target1/target2, their difference-of-differences, target-sequence-only and simple physical/sequence controls. Report per-system correlations/rank and paired uncertainty; only three independent binder systems make cluster confidence limits very weak. No new architecture training on these 50 rows.
5. Family/domain/interface and historical protected-set exclusions precede confirmatory claims. AbDesign, AbBiBench and AB-Bind share PDB/target/antibody lineages; do not train on any such overlaps. Require at least five genuinely independent systems in a **separate prospective measured source** for broad generalization.

## Decision

This is a promising **mechanism diagnostic and matched-baseline panel**, not an independent-family novelty validation. No IQDI/target-correction architecture is authorized for training from this source alone. Exact-mechanism prior art, especially AbBiBench, AlphaBind, de Kanter and antigen-aware inverse-folding work, remains a collision gate. Preserve all negative mappings and outcomes and the original final holdout untouched.

## Prior-art collision discovered after freezing the metadata panel

[ADAPT (2017)](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0181490) already scans 18 alternatives per CDR residue on these solved bH1–VEGF/HER2 complexes, ranks target-specific energy consensus, experimentally validates single mutants and combines them into higher-affinity sequences. Thus the 34 bH1 mutations are historically score-selected and assayed by a target-conditioned design pipeline, not a random prospective mutation sample. They can diagnose modern baseline behavior but cannot support a first-to-learn-target-residue-utility claim, nor should they be treated as an independent test of a newly proposed model trained on overlapping historical data. Preserve this collision and any negative baseline outcome.

### Count correction before outcome analysis

The first source count omitted the final CSV record because its last line lacks a newline; the complete CSV parser in Actions found E2/HM_3BN9 has eight shared keys (including `H:Y99S`), not seven. Initial coordinate run 37528539260 failed at UTF-8 decoding before structures; rerun 37528678807 failed at the stale seven-key assertion after downloading, before producing geometry results. No experimental ΔΔG values or model outputs were analyzed. The frozen selection remains all shared H/L single-mutant keys in the same three metadata-nominated PDB pairs; the corrected exhaustive count is 51. Preserve both execution failures.
