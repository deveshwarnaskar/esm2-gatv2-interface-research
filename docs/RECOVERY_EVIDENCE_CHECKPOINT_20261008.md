# Recovery and evidence checkpoint — 2026-10-08

Status: audit only. Novelty claim: NONE. No new architecture training or holdout evaluation.

## Authoritative state and concurrent work

Read `docs/CHAT_HANDOFF_20261008.md` first on V6, then inspected GitHub branch heads. Initial V6 head was `f103bac4f432f674cd1247a362929c3d75ca6f35`. During inspection another model completed and pushed AbDist at `3b12442c56f4cf0dc5817a7e6e569963d546f652`. This branch starts at that concurrent commit and preserves it. No shared local worktree was edited, no experiment was relaunched, no branch was force-pushed, and no merge was performed.

Protected GitHub heads observed:
- PR #5: `87ec8ce2ec70de49ffc02d271fef691c14a876ce`, open draft.
- PR #6: `5c1506afcc4ffd5f239c577b8974f1b42965a323`, open draft.
- Post-V5 audit: `0674ae279abaf7f9446f04617609a79cf241dbcc`.
- Counterfactual audit GitHub head: `08cd89effadbde5991ddcffc679b122821eb8ffb`. Its local worktree was ahead; it was left untouched.
- V5 baseline checkpoint: `78c165abd64b3961b8a05321c30b3a31f9f791f3`.

## Correct document locations

The handoff's two architecture documents are absent on V6 at f103bac4. They were successfully read at the pinned post-V5 audit head above:
- `docs/INTERACTION_IDENTIFIABLE_SUCCESSOR_DECISION_20261007.md`
- `docs/POST_V5_EXACT_CAPABILITY_AUDIT_20261007.md`

This is branch-specific file placement, not evidence of a safety-related directory failure. The other requested handoff/assignment/collision documents were read from V6. No root AGENTS.md was present at that V6 snapshot.

## AbDist result verification

Concurrent commit 3b12442 contains `results/v6_abdesign_abdist_baseline_20261008/evaluation.json` and its result note. Independently fetched that JSON, the frozen ProteinMPNN evaluation, and the blind manifest from the commit.

Verified:
- 658 unique predictions, exactly source indices 0–657;
- exact row-key set agreement with the frozen blind manifest;
- 14 per-PDB panels and 13 outer antigen-sequence-cluster folds;
- outer test-row counts sum to 658;
- each selected radius/k belongs to the frozen grid;
- equal-PDB mean Spearman recomputes from the per-PDB values;
- every paired per-PDB difference recomputes against the frozen ProteinMPNN evaluation;
- reported original-validation/final-holdout usage flag is false;
- exact fetched-file SHA256 values match the pinned evaluation inputs.

This validates artifact consistency. It does not independently rerun raw-data nested CV, prove split independence, or certify the full execution trace. The concurrent result note reports two deterministic raw-input runs; this audit did not repeat them.

| Baseline | Equal-PDB mean Spearman | Cluster-bootstrap 95% interval |
| --- | ---: | --- |
| AbDist | -0.0728912083 | [-0.2370554009, 0.0835279469] |
| Binder-only ProteinMPNN | 0.1839266690 | [0.0613818767, 0.3137368586] |
| Full-complex ProteinMPNN | 0.1925942597 | [0.0561641765, 0.3348936700] |

AbDist's primary interval spans zero. ProteinMPNN context gain was already not established: median complex-minus-binder Spearman -0.0362634917, interval [-0.1582106141, 0.1446613088]. All panels remain protected-family tainted; these are descriptive results, not independent confirmation or an equal-information architecture contest.

## Documentation checksum errata

The concurrent result note has transcription errors; the committed JSON and executable freeze agree. Correct verified SHA256 values are:
- blind manifest: `da33fa7ccce03b4557d5f6871aba2376f8849575b518b2d849886e7096a7529b`;
- AbDist result JSON: `45626bf15d0f38b8dd3420a3fc4538f044f7a9ceb98992b1ccf032700d13c9cc`.

The new note inserts an extra character in the manifest digest and appends an extra character to the result digest. Preserve the original concurrent commit; apply any direct correction in a separate subsequent commit.

## Current scientific decision

The existing formal V6 decision is `V6_IQDI_NO_GO`, not training approval. The broad architecture ingredients have prior art. The narrow full joint mechanism has neither demonstrated absence of equivalent prior art nor an eligible independent measured cohort.

The frozen V6 screen reports 24/24 mapped candidates protected-family tainted and zero clean paired components. Its five-component external-evaluation requirement is not enough for self-contained training/development/confirmation: the source freeze requires eight components for that split. V5 remains 0/270 eligible competing poses across 0/9 families.

No training specification is frozen by this checkpoint. Keep RFdiffusion outside the core identification question. AA substitutions remain protein-level substitutions; no codon component is introduced.

## Immediate continuation

Finish primary-source joint-capability review and verify the SEPIA data-release statement and usable metadata. Record missing controls, source-access blockers and family-count uncertainty explicitly. A paper's large row count is not a passed family gate. If a new source fails, retain the failure and proceed to a narrower evaluation/identifiability contribution rather than adding another untestable design head.
