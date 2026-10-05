# Post-release independent confirmation: locked data and tests

This phase is exploratory until the exact selection code, inputs, model weights,
endpoints and comparisons are frozen **before** scoring a new complex. The prior
24-run and three-run development findings remain negative or uncertain as
reported. The original 58 validation and 58 final examples are never scored
or used to select architecture here.

## Source and exclusions

Search the RCSB PDB archive for X-ray entries released 2024-06-01 through
2025-06-01, two protein polymer entities and resolution <=3.0 Å. This window
postdates the PINDER 2024-02 release used for training. Fetch RCSB entry
metadata, immutable mmCIF bytes and biological assembly annotation. Keep
heteromeric protein pairs with two canonical observed chains of length 30–256,
total <=384, at least five binder Cα interface residues under the 8 Å rule.
Reject ambiguous chain mappings, disordered/noncanonical residues, and
contacts only present in a crystal lattice. Use one complex per PDB ID.

Export *exclusion keys only* from the three historical manifests; no holdout
coordinates or model outcomes are consumed. Block exact PDB/source overlap and
both-chain homology at >=30% identity with >=80% coverage of each observed
sequence (BLOSUM62 local alignment, gap open -10, extend -0.5). Transitive
components must be whole and family-separated; count families, not residues.
Report the full rejection ledger and a sensitivity screen for shorter domains
and structural similarity. The post-release data remain from the same public
PDB ecosystem and may overlap foundation-model pretraining by related protein
families; do not call them wholly external biological validation.

## Frozen evaluation decision

First confirm the frozen three-seed intrachain adapter against frozen ESM-2
8M and parameter/compute-matched sequence-only and graph-control adapters on
one deterministic 15% masked native binder-interface residue draw per complex.
Report residue and family-macro NLL and family bootstrap intervals; include
component-level outcomes and unsuccessful controls. A graph topology ablation
must preserve binder node count, edge count and distance-feature distribution
while breaking residue-specific correspondence. Do not use new-complex scores
to pick a model or change thresholds.

Native-pose utility requires a separate physically plausible wrong-pose source
with preregistered contact-count, interface-mask and clash matching. The failed
V1–V4 controls do not become evidence by reuse. If credible matched poses are
unavailable, explicitly report pose utility untested. Before any novelty claim,
refresh the exact-mechanism audit against primary implementations/papers.

RCSB API docs: https://search.rcsb.org/ and https://data.rcsb.org/ .

## Data-feasibility amendment before any independent model scores

The initial 2024-06-01 through 2025-06-01 query returned 1,342 entries; 321
passed the metadata sequence/length screen and 64 independent family
representatives survived historical and between-candidate sequence checks.
Coordinate validation of every representative is being archived, including
failed examples. Because the target of 64 coordinate-valid families cannot be
met by only 64 representatives, extend the **release-date upper bound** to
2026-06-01 with every other metadata and homology rule unchanged. Fix a 64-family
target before any independent model score. The earlier attempt is retained as
selection-feasibility evidence; do not turn it into a model comparison.

The strict raw-assembly parse retained 31/64 families; 30/33 exclusions were
reported as missing canonical mapped chains, largely because alternate atom
locations were rejected wholesale. A pre-score refinement accepts the
highest-occupancy backbone atom only when all alternative coordinates are
within 1 Å and occupancy ties differ by <=0.2 Å, retaining a per-complex
alternate-atom audit. Alternate residue identities and unresolved alternatives
remain excluded. This raised the first-window count to 48/64; both attempts
and their rejected IDs are retained. The extended date-window query is still
required to meet the locked 64-family gate.

The extended search returned 2,439 entries; 536 passed the same metadata
sequence/length screen and 104 sequence-separated representatives remained.
An added pre-score accession audit uses RCSB UniProt mappings: reject both
partners sharing one accession, any accession seen in the historical 444
complexes, and all but one representative of any newly accession-linked
component. This leaves 96 candidates for the 64-family coordinate gate.
Unknown accession mappings remain an explicitly reported limitation. The
RCSB response and all accession exclusions are snapshotted before scoring.

The matched training control is a three-seed, five-epoch 229,776-parameter
intrachain adapter trained on the original 228/64 train-derived split with a
deterministic cyclic reassignment of graph **source** residue indices. It keeps
every receiver's edge count, each RBF edge feature, and the multiset of source
degrees. It may make self edges and is explicitly nonphysical. Compare it to
the archived 229,776-parameter native intra-wide and 229,441-parameter
sequence-wide controls, plus the small native intra arm and frozen ESM-2.

The matched three-seed graph-control run completed successfully on the reused
35-family development set. Family-macro NLL was 2.894626 for source-cycle,
2.892874 for native intra-wide, and 2.891423 for sequence-wide. The paired
native-minus-source-cycle delta was −0.001752 (95% family-bootstrap interval
[−0.015342, 0.015059]). This does not establish residue-specific intrachain
information; independent confirmation is still required. Raw runs and their
checkpoints are archived under `results/intra_source_cycle_20260930_1a12e6af/`.
