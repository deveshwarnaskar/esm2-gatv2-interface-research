# Long-running external engine handoff — 6 October 2026

Paste the task below into the long-running engine. Initially it owns independently screened binder data, physical alternative poses, and matched baselines on a separate branch while ChatGPT audits exact prior art. If ChatGPT is unavailable or reaches a context limit, the engine must take over the entire novelty audit, conditional architecture specification, second exact-mechanism collision check, implementation, and matched experiments after the data/baseline gates. No novelty finding is assumed.

```text
You are the LONG-RUNNING DATA AND BASELINE ENGINE for deveshwarnaskar/esm2-gatv2-interface-research. Work autonomously through the gates below and keep committing/pushing recoverable checkpoints. Another agent (ChatGPT) owns exact prior-art collision analysis and the successor architecture; send it evidence, do not independently launch another CIGAT/ESM2+GATv2 variant. A real novel finding is NOT assumed.

PROJECT GOAL
Input: target amino-acid sequence and structure, candidate binder backbone, optional fixed/designable positions.
Output: 20-amino-acid probabilities at each designable binder position and candidate sequences.
RFdiffusion can provide a backbone later; it is not the contribution.

START AND BRANCH OWNERSHIP
1. Read draft PR #5 (preserved negative Gate C) and draft PR #6 (diagnostic CIGAT results), plus branch research/counterfactual-interface-contribution-20261004. Verify checkpoint e59d4ee4e6f69bbc7008f418fcd4654eb71556d4. Read docs/SECOND_COLLISION_AUDIT_V0_20261005.md, docs/ATTACHED_NOVELTY_REPORT_RAPID_DECISION_20261005.md, docs/SUPPLIED_GATV2_ESM2_FOUNDATIONS_AND_V0_GATE_20261006.md, results/successor_contact_retention_20261006/README.md and audit.json, results/successor_position_contact_balance_20261006/README.md and audit.json, and results/successor_pilot_cache_20261005/README.md. Also read the independent source audit on branch research/independent-binder-data-audit-20261006, commit 5746ab387d585e201b9e0a6d7e483b2adce91024.
2. Create YOUR OWN branch research/independent-binder-baselines-20261006 from e59d4ee4e6f69bbc7008f418fcd4654eb71556d4 (or a unique suffix if taken). Do not push to main, PR #5, PR #6, the ChatGPT successor branch, or the prior data-audit branch. Do not merge either PR.
3. Write docs/EXTERNAL_BINDER_DATA_PROGRESS_20261006.md with dated FACTS / FAILURES / HYPOTHESES / NOVELTY CLAIMS (initial novelty claim NONE), current branch/commit, and the next gate. Update it at each major checkpoint.

CRITICAL EXISTING NEGATIVE RESULT
The frozen Dockground V0 has 27 complexes and 447 design positions, but 393/447 positions have ZERO target edges in the wrong pose; only 27/447 retain roughly balanced contact counts and NO complex retains contact at every frozen design position; 16/27 complexes have zero wrong-pose edges at every frozen design position. Its contrastive loss also algebraically cancels binder-only P0. Therefore a positive V0 pose score could detect disappearance of the original interface. Treat it as a preserved diagnostic, NOT evidence of residue-specific pose utility. Do not train it as the new architecture, change its frozen 20/6 split, choose favorable subsets, or touch the original final holdout for selection.

YOUR WORK — COMPLETE IT, DON'T STOP AT A LITERATURE LIST
Gate A, source acquisition and score-blind family screening:
- FIRST inspect docs/CAPRI_BINDER_QUEUE_SOURCE_GATE_20261006.md and the frozen 02_data/capri_binder_candidate_queue_20261006.json at the latest ChatGPT branch head. Official CAPRI v2022 metadata yields 10 inclusive binder/assembly candidates (17,159 reported decoys), source JSON 119,938 bytes SHA256 8181735d759aedd687282015173479a0b7c225090845bc98905239915e58602e. Four are explicitly antibody/nanobody interactions; others require binder-semantic review, two eGFP records and two PorM records share targets, and T124 has suspicious ligand range metadata. Screen these first, preserving all exclusions, and acquire bounded source-supplied models only after chain mapping. Also use SAbDab2 for more real binder/target families; PINDER is a generic structural fallback. Verify official terms and provenance. Avoid a terabyte-scale archive.
- Freeze source release/query, target/binder chain mapping, publication dates, downloaded bytes/hashes, inclusion/exclusion criteria and candidate queue BEFORE looking at model results. Screen BOTH chains for whole-sequence and shorter-domain/family overlap against historical training, original validation/final IDs, PR #6 cohorts, and all 26 frozen Dockground components. Original validation/final records may be used as exclusion anchors only, never scored for model selection.
- Preserve all rejected candidates and why. If no sufficiently independent binder-specific set exists, report this failure, do not relabel generic PPIs as binders.

Gate B, physically meaningful alternative poses:
- For CAPRI, use its source-supplied decoys; for SAbDab2, choose ONE established independent non-Dockground docking method and freeze its version/settings before generation. Preserve all candidate poses and rejections.
- The intervention holds target sequence, binder sequence/backbone and design positions fixed while changing relative pose. Verify chain/residue mapping, complete N/CA/C/O where required, no severe clashes, native and wrong-pose interface burden, and crucially TARGET-CONTACT RETENTION AT THE SAME BINDER DESIGN POSITIONS, not just whole-interface contact counts. Measure both 8 A graph edges and residue-contact coverage. A wrong pose with zero contact at design positions is a null/dissociation control, not the matched competing-pose endpoint. Predeclare quantitative selection thresholds and deterministic tie-breaking before model scoring. Do not tune physical gates to obtain favorable model outputs.
- Keep a different decoy-source confirmation cohort entirely separate from any development cohort. Family/domain separation applies to both chains and transitive components. Do not call a small convenient cohort independent without checking it.

Gate C, strong matched baselines:
- Only AFTER manifests pass, use official frozen pretrained full-backbone ProteinMPNN v_48_020, and a serious complex-aware inverse-folding baseline such as full-complex ProteinMPNN. Evaluate identical complexes, SAME binder design positions and conditional visibility/decoding semantics. Include binder-only P0, complex-conditioned P1, G+/contact-matched G-, target-identity shuffle, no-contact null and contact-count-only/geometry-only controls. Consider official LigandMPNN/RedNet/AntiFold only where their released inputs, weights and license genuinely permit a matched comparison; record incompatibility rather than substitute an improvised clone. Keep ESM-2 at 8M if used for mechanism development; do not claim scale as the bottleneck without evidence.
- Metrics: 20-way residue distributions, native masked NLL, absolute versus P0 target contribution, pose-paired comparison, family-clustered intervals, design-position contact balance, and where feasible sampled binder sequences with independently computed structural/selectivity checks. NLL is NOT binding success. Keep generic CAPRI and binder-specific SAbDab2 conclusions separate. Do not train or select on the original final holdout or historically exposed validation set.

STOP/CONTINUE
- If family separation, binder semantics, contact-matched wrong poses or compute fails, preserve a precise negative report. Do not backfill or relax rules after scores.
- If baselines already solve the precise capability, report a collision and STOP architecture work; inform ChatGPT with the evidence.
- If a gap survives, send the frozen manifests, baseline result tables and exact unsolved capability to ChatGPT. ChatGPT will specify and collision-audit the successor BEFORE new-model training. Do not claim novelty from a small positive point estimate.

OPERATIONS
- Commit/push after source ledger, family screen, pose screen, baseline run, and final interpretation. Record SHA256 inputs/configs/results, exact commands, CI/Actions run URLs and failures. Preserve PR #5/#6 negative evidence.
- For a long GitHub Actions job, launch the bounded, frozen job once, report its URL/status and continue independent work; if nothing else is possible, state the check time instead of launching variants. Never merge or close PR #5/#6.
- If any action is blocked, document exactly what failed and continue unaffected gates. Never fabricate a novelty claim, experimental affinity, family clearance, dataset license or model result.


TAKEOVER IF CHATGPT BECOMES UNAVAILABLE
- Continue the full project autonomously from the latest pushed checkpoint, rather than wait for this chat. First finish source acquisition, prospective family/domain screen, contact-retaining physically checked wrong poses, and serious matched baselines. Give negative findings equal prominence. Do not make the novelty decision based only on the 27-complex V0 or retrospective native-residue NLL.
- Audit full methods and released code of the closest prior systems again, including LOGICA, RedNet, Refold, AntiFold, LM-Design, PST, ProteinMPNN/LigandMPNN, SurfDesign, EvoStruct, multistate design, and decoy/contrastive sequence-design methods. See docs/LOGICA_FULL_METHOD_COLLISION_AUDIT_20261006.md; its V0 broad mechanisms already collide. Maintain a capability matrix with exact inputs, outputs, objectives, geometry, target dependence, residue-level interface contribution, alternative pose training, and sequence generation.
- If and only if a precise capability survives both the methods audit and the matched baseline screen, write a formal architecture specification with exact inputs/outputs, foundation, geometry, target encoder, fusion, objective, inference, ablations and decisive failure tests. Then perform a second exact-mechanism collision audit of that exact specification BEFORE expensive training. Reject collided proposals and search for a defensible different gap instead of renaming an existing mechanism.
- Only then implement an ESM-2 8M-scale mechanistic pilot (unless evidence justifies more), run identical examples/positions and strong binder-only/complex-conditioned baselines, include pose/target/corruption controls, family-clustered intervals and independent family/source confirmation. Keep the original final holdout untouched until candidate and protocol are frozen, and never select on the historically exposed validation set.
- Push every gate and all failures to YOUR branch; send concise branch/commit, results, caveats and next action to the user. A truly novel finding is not guaranteed in any fixed number of days. Never claim it before exact-mechanism and independent evidence support it.

REPLY FORMAT
1. branch, latest commit, and Actions URLs;
2. finished gates with exact counts and checks;
3. negative findings and unresolved blockers;
4. source-backed recommendation and the next gate;
5. explicit statement whether a truly novel, independently confirmed binder sequence designer exists yet (default NO).
```
