# V49 RA-SACT post-RC release finalization checklist — 2026-10-13

This checklist begins **after** the executable release-candidate CI has passed. It contains only governance, authorship, licensing and archival steps. None of these steps authorizes changes to V49 scientific choices or reported results.

## 1. Independent novelty sign-off

Use `docs/V49_HUMAN_SIGNOFF_PACKET_20261013.md` with a protein-ML / computational-biology reviewer.

Acceptable outcomes:

- **A:** sign off as written;
- **B:** wording-only changes to novelty/prior-art framing;
- **C:** an exact full-formulation collision is identified and documented.

Do not treat an AI-generated review as the independent human sign-off.

## 2. Confirm real author metadata

Record and obtain approval for:

- author names and order;
- affiliations;
- corresponding-author name and email;
- ORCID identifiers if used;
- funding statement;
- conflict-of-interest declaration;
- CRediT contribution statement;
- acknowledgement text;
- author approval of the generative-AI disclosure.

Do not infer authorship from Git commit history alone.

## 3. Choose the software license

The release-candidate repository currently has no top-level `LICENSE` file. The copyright holder(s) / submitting author(s) must choose the intended license before public archival. Do not silently add a license without their authorization.

After a license is chosen, add the exact approved license text and ensure any bundled third-party material retains its own required notices.

## 4. Create citation metadata

After the author list is confirmed, add `CITATION.cff` containing at minimum:

- title: `RA-SACT: Regime-Adaptive Sequence-Calibrated Transfer for Low-Shot Partner-Specific Mutation-Landscape Completion`;
- authors in approved order;
- repository URL;
- software/release version;
- release date;
- preferred-citation manuscript metadata if available.

Do not create final citation metadata with placeholder or guessed authors.

## 5. Freeze final manuscript text

Apply only approved wording/metadata/style edits. Recheck that the manuscript continues to state:

- positive sequence-aware gain is concentrated in JUN/bZIP;
- SH3 is negative-transfer/protection evidence;
- cyclin/SCAPER is prospective fallback/protection confirmation, not a second positive-gain result;
- KRAS is retrospective stress-test evidence;
- cyclin representation limitations remain explicit;
- worldwide novelty is not claimed as proven;
- the final validated core does not contain ESM-2, GATv2, RFdiffusion or ProteinMPNN.

Do not alter thresholds, folds, candidate grids, calibration budgets, datasets or already-observed predictions.

## 6. Reconfirm executable release state

Before tagging, verify the latest executable release-candidate CI record in `docs/V49_RELEASE_CANDIDATE_MANIFEST_20261013.md` and ensure no executable scientific file changed afterward without another successful RC run.

Executable release paths are guarded by `.github/workflows/v49_submission_rc_ci.yml`.

## 7. Create immutable release/tag

Only after steps 1–6 are approved:

1. record the final commit SHA;
2. create the immutable version tag/release;
3. include the release identifier in Code Availability and `CITATION.cff`;
4. preserve the release archive/checksum in the submission records;
5. do not force-move the submitted tag.

## 8. Submit

Submit the venue-specific manuscript, cover letter, figures/tables and supplementary/reproducibility material to the selected venue. Preserve the exact submitted PDF/text and repository release identifier.

## Scientific stop rule

The finalization process is administrative. It must not become a new V50/V51 search or a reason to use the sealed holdout for model selection. New datasets after submission should be treated as prospective replication/follow-up evidence.
