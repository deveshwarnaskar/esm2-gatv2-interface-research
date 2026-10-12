# V49 publication figure manifest — 2026-10-12

The final submission figure renderer is `scripts/figures/render_v49_publication_figures.py`. It reads no protected biological data and performs no model selection, tuning, or scientific rescoring. It renders only the frozen aggregate values already preserved in the V49 evidence package.

A local verification render on 2026-10-12 produced the following vector/PDF files:

| Figure file | SHA-256 |
|---|---|
| `Figure1_RA_SACT_architecture.pdf` | `63a348f15adacd2c49a72abd461adb8988fbd554a21e6f4e9c7351ae0c1b5667` |
| `Figure1_RA_SACT_architecture.svg` | `2bad51a6946bf9ee6d81d06be616fbffd2d4df0b0710b2c63fea6fff4a5f265c` |
| `Figure2_cross_regime_performance.pdf` | `4db9d24535e28933a8fd4cd42a7af98bd0461bc8545941ac779155c94ab02b9c` |
| `Figure2_cross_regime_performance.svg` | `1f8ac3bc61a2cb4fb50271795c52a32cbe903ea5290e122b743b8b28dfbceabd` |
| `Figure3A_JUN_ablation.pdf` | `4c0721854683f2c732b66cd5b0feb4a3ef4239dd926a5b4448e52f2c8b976e91` |
| `Figure3A_JUN_ablation.svg` | `6725e4513644061716a84528c07deff20dfe2d8dfb6b8456be59feb2ad6e5f88` |
| `Figure3B_SH3_ablation.pdf` | `104b443449d5e15f22d0626bb7e993fcafaaaebbad9aaa8ec8677cc3a3ff92e4` |
| `Figure3B_SH3_ablation.svg` | `b6999b2aaeeae400c2d75349a7a41620cbbbb123dff4deaafa753a6c9f946a7c` |
| `Figure4_evidence_chronology.pdf` | `f91f25ab88c0c3cd8a5ee713abbc21cba9cb791d35f5d9ee71f0cb1536da2eb6` |
| `Figure4_evidence_chronology.svg` | `e9dca244995c0ab685ffbbbd0406dd11f98c3d55f3eaab8372852ee4bfbe136e` |

Local `SHA256SUMS.json` SHA-256: `202d537adb6e1a2d4e769dc07de5c21d9e115a396aaf001769855643cbd85b69`.

## Figure content

- **Figure 1:** frozen RA-SACT data flow and leakage barrier.
- **Figure 2:** cross-regime summary for JUN, SH3, prospective cyclin/SCAPER, and explicitly retrospective KRAS evidence.
- **Figure 3A:** JUN frozen mechanism ablation.
- **Figure 3B:** MYO3 SH3 frozen mechanism ablation.
- **Figure 4:** evidence chronology from protocol freeze through independent confirmation, retrospective stress test, validation-search closure, and the submission snapshot.

The GitHub Actions workflow `.github/workflows/v49_publication_figures.yml` is configured to render and upload the same PDF/SVG bundle on the submission branch whenever the renderer changes. The generated binaries are build artifacts; the source-of-truth scientific numbers remain the committed machine-readable result/evidence files.
