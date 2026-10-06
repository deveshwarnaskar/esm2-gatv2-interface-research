# Pose-only intervention diagnostic

`scripts/audit_pose_pair_invariance.py` checks a native/decoy PDB pair before any model scoring. Example:

```bash
python scripts/audit_pose_pair_invariance.py native.pdb decoy.pdb \
  --binder-chain C --target-chain A --target-chain B \
  --design-residue 42 --design-residue 43A > pose_audit.json
python tests/test_pose_pair_invariance.py
```

The caller supplies exact PDB author residue IDs and chain mapping; repeat `--target-chain` for a multichain target (CAPRI T050 annotates HA target chains A/B and designed binder chain C). Contact IDs retain target chain, residue number and insertion code. The script **rejects** changed chain residue identifiers/order, residue names, duplicate selected atoms and missing N/CA/C/O. It independently superposes binder and target backbones using a proper Kabsch rotation, reports both internal RMSDs, and reports target displacement after binder alignment. This distinguishes a global coordinate-frame change from a relative target-binder pose change. It then counts C-alpha target contacts (default 8 Å), heavy-atom target contacts (default 5 Å), and full-interface interchain heavy-atom pairs below a descriptive clash cutoff (default 2 Å), including per-frozen-binder-position contact retention.

**Important limits:** default distances are reporting cutoffs, not approved cohort inclusion rules. Freeze all inclusion thresholds, pose source labels and deterministic tie-breaking **before** reviewing likelihood scores. Exact residue numbering/sequence and complete backbone are intentionally required; map source PDBs externally and preserve that map instead of allowing this script to invent correspondences. A decoy can pass coordinate invariance while remaining energetically or biologically implausible. Inspect all-atom chemistry and source docking quality separately. A docking-quality label does not establish a nonbinding phenotype. The script never reads the original validation or final holdout and never chooses a favorable model subset.

Synthetic regression tests cover a known global rotation/translation plus 0.25 Å relative target movement with retained CA and heavy contacts; chain-aware contacts across a two-chain target; and rejection of a target sequence change or missing backbone atom. Tests were run on Python/numpy locally: 3 passed.
