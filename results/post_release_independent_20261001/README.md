# Locked independent confirmation cohort

The 64 records in `manifest.json.gz.part*` are a **selection-only** post-release
RCSB X-ray cohort. `curation_sources.tar.gz.part*` contains the exact catalog
responses, historical exclusion list, family and UniProt screens, curation
scripts, manifest and rejection ledger from the successful Actions run
`36842526559`. No trained model was consulted when selecting examples.

Rebuild and verify the files:

```sh
cat manifest.json.gz.part* > manifest.json.gz
cat curation_sources.tar.gz.part* > curation_sources.tar.gz
sha256sum -c SHA256SUMS
gzip -dc manifest.json.gz > independent_manifest_extended.json
tar -xzf curation_sources.tar.gz -C /path/to/empty/directory
python scripts/post_release/verify_locked.py /path/to/empty/directory
```

The canonical JSON payload digest is
`6ea050c2526f925a793e0f11b9262b41ab5c8c2cba6bbfe455c848cb5640fe3b`.
The 2024-06-01 to 2026-06-01 selection window follows the release of the
historical PINDER records; actual selected release dates range 2024-06-12 to
2026-05-27. Of 2,439 search hits, 536 passed entry metadata, 104 family
representatives remained after sequence screening, 96 after UniProt screening,
and 64 passed coordinate checks in ranked order. The coordinate stage rejected
21 candidates before reaching 64: 15 unmappable/canonical-chain cases, five
observed chains homologous to historical data, and one with an insufficient
interface. Twenty-six accepted entries have resolved backbone alternate atoms
under the predeclared occupancy/geometry rule.

Each accepted PDB ID is absent from the 444 historical complexes assembled
from the pilot, expansion and diagnostic development sources. The curation
screen also compares protein sequences by local BLOSUM62 alignment (>=30%
identity and >=80% bilateral coverage) and RCSB UniProt IDs; it groups the
candidate families transitively and rejects candidates matching historical
chains. `verify_locked.py` independently checks the canonical digests,
candidate/family mapping, release and coordinate metadata, exact chain/PDB
nonoverlap and archive consistency. The source mmCIF byte hashes and URLs are
in each manifest record; the archived manifest contains the derived observed
backbone coordinates, not the original multi-megabyte mmCIF files.

This cohort supports a one-time masked native-residue reconstruction
confirmation with archived ESM-2 8M models. It does not measure binding,
native-versus-decoy pose recognition, or a withheld final test score. The
original validation and final holdout remain untouched for this phase.
