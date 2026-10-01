# Score-blind domain overlap sensitivity

The registered 64-family screen required a BLOSUM62 local alignment with
>=30% identity and >=80% coverage **of both chains**, and rejected shared
RCSB UniProt accessions. This can miss a short domain contained within a
longer historical chain. I checked all 128 new chains against 810 distinct
historical chains (103,680 comparisons) before inspecting any completed
independent model result. `scripts/post_release/domain_overlap_sensitivity.py`
and the full `results/post_release_independent_20261001/domain_sensitivity.json`
record all matches. This is a sensitivity analysis; it does not rewrite the
locked manifest or hide its original results.

Using >=30% identity, >=80% of the shorter chain and >=40% of the longer
chain yields 207 sequence-pair hits across 59 of 64 families. Many are near
30% identity over short alignments and could arise by chance. A stronger,
score-blind screen of >=40% identity across >=40 aligned residues identifies
five complexes for exclusion from a **separately reported 59-family
sensitivity analysis**:

| New complex | Role | Historical PDB | Identity | Aligned residues | Longer-chain coverage |
|---|---|---|---:|---:|---:|
| 10VB | target | 6J9N | 51.5% | 99 | 67.8% |
| 8SE7 | target | 8ALO | 45.5% | 77 | 40.5% |
| 8VSR | binder | 8F4F | 42.0% | 50 | 51.5% |
| 9H1N | target | 6OWG | 45.7% | 46 | 46.0% |
| 9W3A | binder | 5X42 | 40.3% | 72 | 46.2% |

The 64-family analysis remains the registered result. The 59-family
reanalysis removes these five by sequence only, before looking at model
outcomes, and will report all arms and negative controls with the same masks.
The shorter-domain threshold is an exploratory sensitivity choice, and the
remaining 30–40% short-domain matches and possible remote structural homologs
remain limitations. Post-release PDB time separation alone is not proof of
complete evolutionary independence. A future confirmation cohort should use
domain-aware homology and structural clustering **before** its final lock.
