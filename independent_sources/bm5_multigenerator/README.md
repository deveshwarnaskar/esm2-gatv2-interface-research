# BM5 multi-generator source freeze — 2026-10-05

This directory freezes score-blind source metadata for Zenodo record `4012018`, "A protein-protein docking decoys set from three different rigid body methods" (DOI `10.5281/zenodo.4012018`). No inverse-folding or successor-model score was used to create this source manifest.

The downloaded raw Zenodo API metadata had SHA256 `cd186c24936198436c141f568f40348944e07e8227a9ef5c4927f0ec25b002bb`. `source_manifest.json` has SHA256 `215e9ba35f64d2b1f4c128b169fc956d6363543b2ef96427c28b340cc09027ef` and records all 231 target archives, sizes, MD5 checksums, stable download URLs, direct repository-ID exposure flags, placeholder/tiny flags, and deterministic B0 ranks.

The direct exposure scan is pinned to the pre-benchmark Git tree `f24a485a1892159f52f3dd179b1789ffb5dfe57d`, preventing the benchmark's own later files from changing the selection. Binary blobs are ignored by the exposure scan.

Before inspecting any structural archive, the fixed B0 source-format target is `2OT3`, selected as the lowest SHA256 rank under seed `pose-intervention-bm5-v0` among archives >=1,000,000 bytes whose target ID did not occur in that frozen pre-benchmark Git tree. Its archive size is `173184712` bytes and expected MD5 is `90786df8874d7ec66540a9954b5bcda5`.

B0 is only a source-format feasibility check. Formal sequence/domain family screening is deferred to B1 and must occur before any model-scored benchmark target set is frozen. The original PR #5 validation and final holdout remain unused.
