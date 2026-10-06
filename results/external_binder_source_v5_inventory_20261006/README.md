# V5 deterministic RCSB source inventory

Status: **13 new source-eligible records frozen before family screening; no model output read.**

The prospectively frozen official RCSB full-text query `de novo designed binder` returned 92 entries. Fourteen were already reviewed in V3/V4 and were excluded from new-addition counting by provenance. The source filter then applied only official entry/polymer metadata and experimental coordinates.

Observed source result:
- query entries: 92
- metadata fetch errors: 0
- previously reviewed V3/V4 query entries: 14
- new source-eligible records: 13
- preserved source/provenance/metadata/coordinate rejections: 79
- source inventory SHA256: `6f44f7e8505eec639e0dddbadf370b4eae40d3ef4503d670c16934adf7b5dadb`

The 13 new source-eligible PDB entries are `9DIS`, `9BK5`, `9FKD`, `8SK7`, `7TYD`, `7ZSD`, `9NNF`, `7ZSS`, `7ZRV`, `7XGE`, `22XC`, `9DNN`, `7XAD`. Exact binder entity/chain, every non-binder protein target entity, release date, coordinate hash, atom completeness and native <=5 A contact count are preserved in `source_inventory.json`.

Source eligibility is not family independence, pose eligibility, experimental affinity or novelty evidence.
