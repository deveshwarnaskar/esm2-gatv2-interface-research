# Established 8M structure-aware baseline on identical masked residues

The independent result does not show that the small intrachain adapter
improves frozen ESM-2 on new families. The close published Protein Structure
Transformer (PST) directly tests whether a substantially pretrained
structure-aware **ESM-2 8M** can recover native masked residues on the same
64 complexes. Use the authors' official `pst_t6_so` checkpoint and source
commit `57d9dcd8200900504a19de459450e137867262d7`, without fitting or
selecting on this cohort. It was trained on approximately 542,000 predicted
SwissProt structures with the ESM-2 transformer frozen.

Represent each binder alone with its observed intrachain Cα graph at 8 Å,
excluding unresolved nodes and self edges. Tokenize with the official ESM
alphabet, keep the **same 201 fixed mask positions and native binder input**
as every previous comparison, and use PST's original two-layer GIN graph
extractor and native masked-token head. Normalize logits over the same 20
canonical amino acids. Report all per-family rows, macro and micro metrics,
paired 64-family NLL versus frozen ESM-2, and the score-blind five-family
exclusion sensitivity (59 families, 188 masks). Verify the manifest and
archived score hashes before any model forward; record the actual official
checkpoint byte hash and upstream code commit.

PST sees no target chain or target pose. Its far larger structural pretraining
set and architecture make this a **descriptive external baseline**, not an
equal-budget trial. SwissProt-derived model pretraining can contain homologs
of test proteins even when their PDB structures postdate PINDER; a positive
result would not make our adapter novel or prove target-pose utility. Failure
to install or retrieve the official checkpoint is reported as a failed
benchmark, never replaced with a differently initialized model.

Primary source: [Hartout, Chen et al., Bioinformatics 2025](https://doi.org/10.1093/bioinformatics/btaf582); [official code and checkpoint listing](https://github.com/BorgwardtLab/PST).
