# Score-blind coordinate mapping diagnosis

The failed 24-family curation accepted 18/36 coordinate-qualified families. [Hosted diagnosis 37186594417](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/37186594417) re-fetched the exact assembly sources for all 15 entries reported as lacking a canonical mapped chain. The complete public-chain audit with source SHA256 values is in `mapping_diagnosis.json`.

Twelve fail because an expected assembly chain is absent or a present observed chain has fewer than 30 canonical residues. The remaining three contain ambiguous alternate backbone positions under the existing curation gate: 9FKM (C at residue 32 differs by 0.237 Å in tied alternatives), 9CCV (N/CA/C at residues 455–456 differ by 0.246–0.394 Å), and 8Q6I (N/CA/C at residues 32–33 differ by up to 1.751 Å). The original rule rejects tied alternatives separated by over 0.2 Å or any alternate backbone spread over 1 Å. The first curation also rejected three additional candidates whose observed chains were homologous to historical entries. None of the 18 rejected coordinate candidates was reinstated or scored.

This diagnosis explains the 24-target shortfall without changing inclusion thresholds after observing the 18-family model results. The original validation and final holdout remain untouched.
