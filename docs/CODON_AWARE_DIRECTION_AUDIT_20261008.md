# Codon-aware direction audit — 2026-10-08

**Status: DO NOT ADD CODON MODELING TO THE CURRENT ARCHITECTURE. Novelty claim: NONE.**

This audit was performed because the project explicitly distinguishes amino-acid substitutions (for example `L42Y`) from nucleotide/SNP changes and requires a separate prior-art check before any codon-aware extension.

## Fresh prior-art check

The codon-aware space is already active and experimentally supported:

- Outeiral & Deane, *Nature Machine Intelligence* 2024, showed that codon-language embeddings can outperform amino-acid representations on several protein-engineering-relevant tasks and capture DNA-level information not present in amino-acid-only models.
- SynCodonLM, *Nucleic Acids Research* 2026, explicitly separates synonymous codon choice from amino-acid semantics through synonymous-constrained masking and reports gains on DNA-level benchmarks including expression.
- Heuschkel et al., *Directed Evolution in Codon Space* (bioRxiv 2026), use SynCodonLM-guided synonymous sequence refinement and report improved recombinant expression for 17/23 antibody-based therapeutics without changing the encoded protein sequence.
- Multiple 2025–2026 codon/mRNA language-model and ML optimization systems already target host-specific expression, mRNA abundance/stability, translation and manufacturability.

## Scientific relevance to CIGAT-ESM2

Codon choice can matter for expression, translation and some folding-related effects, but the current core question is target-specific **protein-level** sequence design. ESM-2 and ProteinMPNN operate on amino-acid identities, and the measured mutation datasets currently under audit are protein-level substitutions.

Adding a codon branch now would introduce a second optimization layer with a different causal endpoint (expression/manufacturing) without solving the current missing ingredient: a clean, family-generalized experimentally measured target-specific interaction dataset.

It would also create serious identifiability problems: a changed amino acid and its codon cannot be disentangled from one another unless the experiment contains synonymous variants or otherwise controls DNA-level effects.

## Decision

Do **not** silently reinterpret amino-acid mutations as SNP/codon events and do **not** use a codon module merely to manufacture apparent novelty.

A later two-stage pipeline could legitimately optimize:

1. amino-acid sequence for fold/interaction properties; then
2. synonymous coding sequence for host-specific expression/manufacturing;

but both stages have substantial prior art and the combination alone is not a defensible architectural novelty claim.

Codon modeling is therefore outside the present architecture search unless a future experiment supplies matched synonymous-expression data and a biologically justified hypothesis that cannot be addressed by existing codon-optimization methods.
