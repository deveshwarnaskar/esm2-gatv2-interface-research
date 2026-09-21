"""PURPOSE: Reproducible training of the frozen-backbone reference adapter.
BIOLOGICAL MEANING: Learn masked native residue conditionals, not binding energy.
INPUT: Ragged batches of tokens [1,L+2], graphs [2,E], masks [L].
OUTPUT: Adapter checkpoints, optimization histories and selected models.
MATH: Mask-count-weighted cross entropy; only adapter parameters are optimized.
PREREQUISITES: Autograd, AdamW, train/validation separation.
SOURCES: https://github.com/facebookresearch/esm
"""
