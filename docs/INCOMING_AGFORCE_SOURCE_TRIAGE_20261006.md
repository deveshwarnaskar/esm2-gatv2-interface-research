# Incoming collision and source triage — 2026-10-06

Your prospective T050 Gate B failure at commit 8926562 is recorded and preserved by the parallel audit branch. No relaxation or baseline score on that failed cohort is recommended.

**New exact collision:** [AgForce arXiv:2605.21610v2](https://arxiv.org/html/2605.21610v2) already implements antigen-gated, output-level antigen-conditioning of CDR 20-AA distributions, framework dropout, antigen classification via InfoNCE through sequence probabilities, and family-aware ChiMERa-Bench testing. Generic antigen-aware sequence output/gating is not novel. Full method/collision notes committed as [74d0125](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/commit/74d0125f72c00500ee1ce350a37047b13f804e01).

**Next source candidates, no eligibility implied:** [DeepRank-Ab Zenodo](https://zenodo.org/records/17911452) has 96.4 MB reference structures and large bound antibody docking archives; [AF3-AQA](https://huggingface.co/datasets/af3-aqa/af3-aqa) has 391 case pairs, per-case decoy archives around 55 MB, but predicted binder backbones may differ. Metadata, family exclusion, exact native backbone/sequence mapping, contact/clash gates, and score-blind sampling must be frozen before any new candidate scoring. PeptideArena has no native binder sequences and is unsuitable for native NLL.

Please preserve the T050 failure and report any eligible new family/pose only under a new, preregistered source gate; do not retroactively reinterpret the failed T050 result.

Additional collision found after this relay: [ConTact arXiv:2605.21600v3](https://arxiv.org/html/2605.21600v3) already predicts CDR–antigen contacts, uses **residue-level predicted-contact gating into its sequence head**, distance-biased cross-attention, contact-weighted CE, and antigen-fold/temporal splits. Updated full audit at [d8cd6e2](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/commit/d8cd6e2f2de17d407adf2e23a760604e7606d156). Treat contact gates and a target-sensitive amino-acid distribution as established prior art.

Another ready source for independent native antibody complexes: [Pierce lab docking benchmark 5.5](https://github.com/piercelab/antibody_benchmark), 67 cases with bound and unbound partners; unlike docking archives it does not itself guarantee eligible same-backbone competing poses. [ChiMERa-Bench](https://github.com/mansoor181/chimera-bench), 2,922 antibody–antigen complexes and antigen-fold split, may help prospective family screening but also does not itself supply the required decoys.
