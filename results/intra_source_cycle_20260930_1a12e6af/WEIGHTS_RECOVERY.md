# Archived source-cycle weights: integrity repair

The source-cycle training artifact from [run 36759226227](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/36759226227), artifact `11119015145`, contains complete 922,851-byte `best.pt` files for seeds 7, 17 and 27. The initial commit `1bf0deb` uploaded each as a 786,445-byte truncated Git blob because the transfer output hit a size cap. The original `SHA256SUMS` already recorded the *complete* bytes, so this defect is directly detectable. The failed [confirmation run 36843532303](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/36843532303) passed the 64-family archive gate and failed on `torch.load` after a previously valid arm, with no final score artifact.

This checkpoint replaces those three broken blobs with four byte-identical
chunks per seed, extracted from the original successful Actions artifact.
The initial chunk upload accidentally omitted `part03` for every seed; the
checksum gate in retry [36844233866](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/36844233866) stopped before any scoring. The omitted pieces are now included and the workflow explicitly checks each reconstructed file length and hash.
Reconstruct all files and check their hashes before using them:

```sh
for seed in 7 17 27; do
  cat "results/intra_source_cycle_20260930_1a12e6af/seed_${seed}/best.pt.part"* > \
    "results/intra_source_cycle_20260930_1a12e6af/seed_${seed}/best.pt"
done
sha256sum -c results/intra_source_cycle_20260930_1a12e6af/SHA256SUMS
```

Expected SHA-256: seed 7 `2c77d7d6fa29d7a48745ec2afe2f981bcb6d5052c074cfc1a17427ad9239eba1`, seed 17 `4b557becaecc94ab138c4907f9b94b33d42bcc1fe838601f57f70d1b68865cfa`, seed 27 `0faa270b11a07b5f93d24bb2460ede484ce9f16182ae816e49b7033f4a909975`.

The experiment's original result JSON and negative interpretation remain
unchanged; this repair concerns only the recoverability of model weights.
