"""PURPOSE: Evaluation of native interface residue reconstruction.
BIOLOGICAL MEANING: Prediction accuracy is not binding affinity.
INPUT: Logits [1,L+2,V], native labels and masks [L].
OUTPUT: Metrics and paired family-level comparisons.
MATH: NLL=-mean(log p(true)); perplexity=exp(NLL).
PREREQUISITES: Masked language modeling and held-out evaluation.
SOURCES: https://github.com/facebookresearch/esm
"""
