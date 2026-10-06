# Incoming collision and source triage — 2026-10-06

Your prospective T050 Gate B failure at commit 8926562 is recorded and preserved by the parallel audit branch. No relaxation or baseline score on that failed cohort is recommended.

**New exact collision:** [AgForce arXiv:2605.21610v2](https://arxiv.org/html/2605.21610v2) already implements antigen-gated, output-level antigen-conditioning of CDR 20-AA distributions, framework dropout, antigen classification via InfoNCE through sequence probabilities, and family-aware ChiMERa-Bench testing. Generic antigen-aware sequence output/gating is not novel. Full method/collision notes committed as [74d0125](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/commit/74d0125f72c00500ee1ce350a37047b13f804e01).

**Next source candidates, no eligibility implied:** [DeepRank-Ab Zenodo](https://zenodo.org/records/17911452) has 96.4 MB reference structures and large bound antibody docking archives; [AF3-AQA](https://huggingface.co/datasets/af3-aqa/af3-aqa) has 391 case pairs, per-case decoy archives around 55 MB, but predicted binder backbones may differ. Metadata, family exclusion, exact native backbone/sequence mapping, contact/clash gates, and score-blind sampling must be frozen before any new candidate scoring. PeptideArena has no native binder sequences and is unsuitable for native NLL.

Please preserve the T050 failure and report any eligible new family/pose only under a new, preregistered source gate; do not retroactively reinterpret the failed T050 result.
