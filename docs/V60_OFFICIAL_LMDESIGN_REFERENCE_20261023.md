# V60: faithful LM-Design 650M reference gate and verified original ProteinMPNN-CMLM encoder

Date: 2026-10-23. Worktree: `D:\V60_Official_LMDesign_Baseline_20261023`.
Branch: `research/v60-official-lmdesign-baseline-20261023`.
Parent commit: V59 `70ad517`. Original final holdout, PR #5/#6 and prior negative results unchanged.

## Why the paper works while our V59 has not reproduced it

| Key difference | Original authors' LM-Design | Our V59 |
|---|---|---|
| Structure encoder | Trained ProteinMPNN-CMLM | Different CA-only ProteinMPNN checkpoint |
| Pretrained language model | ESM-2 650M (published multichain checkpoint) | ESM-2 8M |
| Dataset/training | Broad CATH/multichain data, extensive optimization; ByProt config max_steps=200000 | 222 training / 62 reused development complexes, 2 epochs |
| Integrated block | Original structural cross-attention + bottleneck FFN inside ESM transformer block | Custom smaller last-layer adaptation |
| Refinement | Original learned 5-iteration denoising | Different five-step argmax heuristic |
| Tested task | Full fixed-backbone sequence design and native recovery | Interface masked-residue NLL/top-1 on reused development data |

Official papers demonstrate recovery improvement **on their datasets and models**. This does not establish that our small V59 must improve a different masked-interface task. V59 did not compare fairly to the original authors' released 650M baseline; it was a scaled architecture-inspired implementation, not a reproduction.

## What was actually executed on Windows/WSL now

1. Cloned original ByProt repo separately, commit `dd279dc85f76ee2c28c819b71bf3911b90159f0a`, path `D:\LMDesign_Official_Reference_20261023`. Source: https://github.com/BytedProtein/ByProt.
2. Downloaded original **ProteinMPNN-CMLM** pretrained weights, Zenodo `protein_mpnn_cmlm.zip`, 18,145,476 bytes, **published MD5 `ce6b55d78450fb022d3174993ae5bdef` VERIFIED**. Zip includes official `checkpoints/best.ckpt` (20,097,015 bytes) and original Hydra config.
3. Loaded **the exact original ByProt source** `protein_mpnn_cmlm/features.py` and `encoder.py` without modifying it. Strictly loaded all pretrained encoder state dictionary keys (73 tensors), no missing/unexpected weights. This is **the correct family of pretrained structural encoder** LM-Design uses rather than V59's CA-only encoder.
4. Ran the model on original `ByProt/examples/3uat.pdb`: 276 residues chain A, 14 residues chain B with complete N/CA/C/O atoms, **290 residues total**; output tensor shape **[1,290,128]**, all finite, 48-neighbor structural graph. Mean absolute feature 0.23874053359031677. Result JSON: `results/v60_official_cmlm_structural_smoke.json`.
5. Four tests passed: upstream source check; reject wrong official checkpoint archive; strict pretrained weight load; two-chain protein structure features finite.
6. Built `scripts/v60_official_lmdesign_gpu.py`, which loads the **real published 650M checkpoint** plus upstream ByProt `Designer` without changing model internals, and invokes **five-step denoising**. This runner passed Python compilation and source-only preflight; **650M inference has not run**.
7. Built `scripts/v60_kaggle_official_setup.sh` to attempt the full upstream 650M model on a free GPU-enabled Kaggle notebook. Bash syntax checked, and the local no-NVIDIA-GPU guard intentionally exits with code 3. **GPU dependencies and original 650M evaluation have not been executed or validated on Kaggle.** A launch on Kaggle requires user-authorized notebook/GPU runtime, internet access, and compatibility with pinned historical ByProt packages.

### Hardware and download constraints, not architecture excuses

The Windows machine currently has 8 GB total RAM, below 1 GB free, Intel integrated graphics, and no CUDA NVIDIA GPU. WSL is capped at approximately 3.6 GiB RAM and 1 GiB swap. The published `lm_design_esm2_650m_multichain.zip` alone is **1,610,739,786 bytes**, before ESM-2 pretrained backbone and program-memory overhead. An attempted local checkpoint transfer did not finish; concurrent partial downloader instances were stopped and the incomplete/corrupt archive discarded. Do not call this a successful 650M run or load weights as if present.

There is no working local Kaggle API authentication/CLI; presence was checked without reading any credentials. The user may run `scripts/v60_kaggle_official_setup.sh` from a GPU Kaggle notebook **after uploading that script** or selecting an authorized connected GPU execution environment. It downloads the actual published 650M multichain archive, checks MD5 `8db9b46447b213c054dcd40f41988228`, extracts the official .hydra experiment/checkpoint and calls ByProt `Designer` with official five-step denoising. The setup path has not yet been GPU-tested, so dependency incompatibilities are possible.

### Command (working now, no GPU)

```bash
PY=/mnt/d/RA_SACT_ExternalBenchmark_20261021/.venv_metalic/bin/python
ROOT=/mnt/d/V60_Official_LMDesign_Baseline_20261023
$PY "$ROOT/scripts/v60_download_official_cmlm.py" --directory "$ROOT/external"
$PY "$ROOT/scripts/v60_official_encoder_probe.py"
$PY -m unittest discover -s "$ROOT/tests" -p test_v60_official_reference.py -v
$PY "$ROOT/scripts/v60_official_lmdesign_gpu.py" --check --byprot /mnt/d/LMDesign_Official_Reference_20261023
```

**Only source/encoder verification ran locally; all 650M result fields remain unevaluated.**

## Research next steps after actually executing original 650M

Run official 650M pretrained LM-Design checkpoint on its own native task and a fixed non-overlapping multichain benchmark *before* integrating any GATv2 modifications. Then compare original checkpoint predictions with (a) a new trained GATv2 structural-key adapter and (b) ordinary mean aggregation, with matched compute/training and family split. Preserve the original code and checkpoint for the published baseline (no silent modifications). A publishable model requires replicated prediction improvements and a confirmed mechanism contribution, not just a distinctive wiring diagram or better results on the repeatedly reused 62-complex set.

## Provenance

- Official ByProt source: https://github.com/BytedProtein/ByProt (original repo is not vendored).
- Published models: https://zenodo.org/records/10046338
- Original paper: https://proceedings.mlr.press/v202/zheng23a.html
- Our V59 negative/small-positive checkpoint: PR #21.
- No use of original final sealed holdout.
