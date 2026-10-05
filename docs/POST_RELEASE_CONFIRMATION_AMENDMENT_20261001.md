# Locked confirmation comparison amendment (before completed scores were viewed)

The first scoring attempt [36843532303](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/36843532303) failed because the repository copy of the source-cycle checkpoint had been truncated during transfer; the original source-cycle training artifact and checksum were intact. It produced no completed result artifact. The repair and integrity check are in `results/intra_source_cycle_20260930_1a12e6af/WEIGHTS_RECOVERY.md`.

The first retry was started with the original frozen ESM-2, intra-small,
intra-wide, sequence-wide and trained source-cycle arms. Before reading any
completed independent score from that retry, the confirmation comparison was
expanded to include **two already-trained and archived development arms**:
pose-wide (229,776 adapter parameters) and joint (229,507 parameters). Their
weights come from the same 24-run, three-seed, five-epoch successor experiment
and are never fitted or selected on the 64 new families. These additions
directly compare the target-pose and combined designs under identical
sequence masks and budgets. Pairs now reported include pose-wide minus
sequence-wide, pose-wide minus intra-wide, and joint minus each of these
three. Negative results remain part of the full report.

The 64-family manifest digest, data selection, masks, model checkpoint
provenance, inference code for the original arms and original validation/final
holdout restriction remain locked. These additional retrospective arm
comparisons are exploratory because the designs were previously compared on
the reused development set. Native-pose masked reconstruction still does not
measure causal pose discrimination; a separately matched **physical** decoy
is needed for that claim.
