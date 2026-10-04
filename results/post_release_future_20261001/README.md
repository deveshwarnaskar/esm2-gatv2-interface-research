# Domain-aware future cohort: failed target, preserved outcome

The score-blind curation [workflow 36847239614](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/36847239614) requested 24 family-separated, coordinate-qualified complexes. Its final gate failed: only **18** passed. The failed run and its complete artifact are retained. No model score was read before this archive and the exploratory scoring protocol were committed.

The RCSB search through 1 October 2026 returned 2,774 entries. The whole-chain and embedded-domain screens against 508 historical entries left 42 families; the UniProt screen left 36. Coordinate checks accepted 18 and rejected 18 (15 had no canonical mapped assembly chain; three observed chains matched historical sequences). The 18 records have 1,643 observed binder residues, are released after the PINDER cutoff, and have zero PDB ID overlap with the historical catalog. The original validation and final holdout are untouched. Sequence screens reduce known overlap but cannot prove evolutionary independence or training-set absence for external models.

`curation_attempt.zip.part00`–`part04` concatenate to the exact uploaded Actions artifact, SHA256 `81530af9a3044f4bacbfb85795b0d27b31165bd237fe9050d889dde712f0d8c9`. It contains all 13 source, screen, audit and manifest snapshots. `manifest.json.gz` SHA256 is `d9dcf77a42139e50d890d9bb8054e57b6604a66a0a8348f71a0651571bd85b1a`. The canonical payload SHA256 is `1a1e1007dd03d52e9a2ccfcf9ad79dbed98fa15c05aed9f20452485fcefb896c`.

Rebuild and verify:

```sh
cat results/post_release_future_20261001/curation_attempt.zip.part* > /tmp/future_attempt.zip
echo '81530af9a3044f4bacbfb85795b0d27b31165bd237fe9050d889dde712f0d8c9  /tmp/future_attempt.zip' | sha256sum -c
echo 'd9dcf77a42139e50d890d9bb8054e57b6604a66a0a8348f71a0651571bd85b1a  results/post_release_future_20261001/manifest.json.gz' | sha256sum -c
```

The 18-family score pass is **exploratory**. It uses the frozen masked positions and archived weights for frozen ESM-2 8M, intra, intra-wide, native source-cycle, acute source-cycle, sequence-wide, joint and pose-wide. It is neither a replacement for the failed 24 target nor a powered final confirmation. Report all per-family results and paired family bootstrap intervals, without selecting another architecture on this small set.
