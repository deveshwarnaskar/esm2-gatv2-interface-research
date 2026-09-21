"""PURPOSE: Real-complex input utilities for the unchanged CIGAT-ESM2 model.
INPUT: Explicit chain sequences and experimental backbone coordinates.
OUTPUT: Aligned residues, directed graphs, tokens and split validation.
SHAPES: Backbone [L,3,3] (N,CA,C; xyz), masks [L], tokens [1,L+2].
MATH: Residue i maps to ESM token i+1; geometry uses Euclidean distances.
PREREQUISITES: Python dataclasses, tensors, PDB residues, masked language models.
REFERENCES: https://github.com/pinder-org/pinder ; https://github.com/facebookresearch/esm
"""
