# V49-guided family-scaffold ProteinMPNN: design-time integration (22 October 2026)

## Result and scientific scope

**This branch implements and executes a genuine generation-time combination of frozen V49 with OFFICIAL pretrained ProteinMPNN, on three real experimentally solved protein-family structures.** This is not a final-reranking script. V49 source-only mutation-response estimates are standardized and converted into the official `bias_by_res_jsonl` format that ProteinMPNN directly adds to its *amino-acid sampling logits while choosing sequences*. Also loaded are the official ProteinMPNN weights `v_48_020.pt` and deposited PDB 1FOS, 1JUN, 1T2K.

**Outcome:**
- The in-family **retrospective single-mutation** benchmark shows improved ranking of known JUN mutation-response outcomes when V49 information is supplied to ProteinMPNN's backbone-derived amino-acid preferences.
- Actual constrained **multi-substitution sequence generation** ran for three templates, with 4 control and 4 V49-guided samples per template. At alpha=1/temperature=0.2, V49 changed all 4 sequences for FOS, but none for JUN and ATF2.
- No de novo binder binding success, physical affinity or stability advantage has been demonstrated; no independent **docking/refold model** has been run. These are **family-scaffold redesigns**, not RFdiffusion-generated new backbone architectures.
- V49 needs measured (or explicitly computationally simulated) *matched source mutation-response landscapes* and a target calibration panel; its current predictions do not extend reliably to unseen **multi-substitution combinations** or novel backbone architectures. The model's numbers are not docking scores.

## Real inputs and source integrity

- Official ProteinMPNN GitHub `dauparas/ProteinMPNN`, commit version recorded in generated FASTA headers, official weights from `vanilla_model_weights/v_48_020.pt`; CPU runs under Ubuntu WSL.
- The original public JUN 2024 BindingPCA response assay `jun_data3.xlsx`, verified SHA256 `05a1bb524290bd5f9c85c3cb6db6654f831b7207e397feca7fdd2cbf59b7f236`; 52 target partner contexts and 294 matched single mutations.
- Frozen V49 source-only 6-fold policy: each target's 12 calibration outcomes are visible, its other **282** outcomes are withheld until after all model scores and prior strengths were fixed.
- Experimental complex templates with verified per-residue mapping: FOS (1FOS chain F), JUN homodimer (1JUN chain B), ATF2 (1T2K chain C). **All 29** assayed JUN mutation positions align exactly to the reference amino-acid identity in each PDB binder chain. Historical PDB/assay mismatches at other residues are preserved and documented in the preceding branch. No coordinates were fabricated.
- Official ProteinMPNN backbone-only unconditional per-residue logits were computed for the **real full complex structure** with only the binder chain designated for redesign; native PDB chain sequence was checked against the model's output `design_mask`. This prevents erroneously mixing chain A/E/F or including DNA as mutable residues.
- For the 294 assayed mutations, V49 responses are standardized **using V49 predictions only**, then added to standardized ProteinMPNN single-mutant logit margins. The strength grid (0,0.25,0.5,1,2) is **predeclared and fully reported**. `alpha=1` was set as the generation strength before held-out evaluation. Do not pick a winner post-hoc.

## Retrospective held-out SINGLE-MUTATION ranking (282 variants per context)

| Partner context | ProteinMPNN only | ProteinMPNN + V49 alpha=1 | ProteinMPNN + V49 alpha=2 | V49 alone |
|---|---:|---:|---:|---:|
| FOS | 0.71236 | 0.88449 | 0.92191 | **0.95581** |
| JUN | 0.55224 | 0.86641 | 0.92984 | **0.96351** |
| ATF2 | 0.55582 | 0.67851 | 0.69985 | **0.72174** |

Metric: Spearman correlation against withheld single-mutation **BindingPCA assay responses**. These are previously developed JUN-family contexts, not an independent novel family validation. Combining two priors **improves the structural designer's ranking** of measured mutants, but V49 alone remains better; this does not establish that ProteinMPNN-guided multi-mutant *generated sequences* have stronger binding or are more stable. The 0.712→0.884 FOS score is not a "17% success improvement" and must never be advertised as such.

Full precisions@5/10/20 and all alpha values: `design_prior_benchmark.json`.

## Actual generation: matched experimental PDB backbones and paired seeds

Official ProteinMPNN sampling with binder-only design, fixed target chain, `temperature=0.2`, `seed=20261022`, 4 candidates/arm. In each arm, all binder residues **outside the 29 assayed/mapped sites were frozen** through official `fixed_positions_jsonl`. Per-position V49 bias uses official `bias_by_res_jsonl`; the control omits only that bias file, with other inputs identical.

| Template | Paired generated sequences changed by V49 | Number of native-relative substitutions in control sequences | Guided sequences |
|---|---:|---|---|
| 1FOS JUN–FOS | **4/4** | 21, 18, 20, 20 | 23, 21, 22, 22 |
| 1JUN homodimer | **0/4** | 0, 0, 0, 0 | 0, 0, 0, 0 |
| 1T2K JUN–ATF2 | **0/4** | 18, 18, 18, 18 | 18, 18, 18, 18 |

**Important limitation:** Although every *changed position* is among the 29 assayed JUN positions, the DMS contains only 294 possible mutant identities, not all 19 choices per position. A nontrivial number of sampled individual amino-acid substitutions were **outside those supported 294 mutation IDs** and therefore lacked any V49-specific score (score bias defaults to 0, not assumed favorable). For FOS, the control samples contained 8–10 supported substitutions and 10–12 unsupported; the guided samples contained 12–14 supported and 8–10 unsupported. For ATF2 each sample contained 11 supported and 7 unsupported; JUN produced native sequence at all four trials. These checks are in `generated_candidate_integrity.json`.

**Do NOT sum the individual V49 mutation scores to claim a multi-mutant binding response.** Effects can be nonadditive (epistasis); multi-substitution sequences are out-of-distribution for the current single-mutant experimental training matrix. A meaningful future design sampling run should further constrain choices to response-supported amino acid substitutions or learn a separately validated epistasis-aware model.

## How the prior influences generation

The official ProteinMPNN supports a per-PDB, per-chain, per-residue, per-amino-acid numerical bias matrix `bias_by_res_jsonl`, shape `[n_structure_residues,21]`. The learned backbone-conditioned amino-acid logits can be changed at **sequence-generation time**:

```text
position_bonus(i,aa) = clip( alpha * zscore(source-only V49 prediction of (i,aa)), -2,+2 )
ProteinMPNN sampling logits(i,aa) += position_bonus(i,aa)
```

Only mutation IDs with verifiable alignment to the native binder and valid experimental-family predictions receive a bias. Others receive zero and are tracked as unsupported; all nonassayed binder positions are held fixed in the actual generation runs. This directly connects a V49 response model to a **real structural sequence generator** without claiming that the V49 method has become an end-to-end trainable transformer.

## Reproduction

The original 33 MB JUN workbook and the official pretrained ProteinMPNN repo/weights remain local external dependencies; **the proprietary/archived model weights are NOT committed**. Frozen V49 source code, structurally mapped PDBs, benchmark scripts and JSON results are versioned.

```bash
export PYTHONPATH=src:.
P=benchmarks/v49_family_guided_mpnn_20261022
python $P/evaluate_design_time_prior.py --repo . \
 --workbook /path/to/jun_data3.xlsx --mpnn-dir /path/to/ProteinMPNN \
 --out $P/design_prior_benchmark.json --generate-alpha 1.0
python $P/make_family_fixed_positions.py --benchmark $P/design_prior_benchmark.json \
 --mpnn-dir /path/to/ProteinMPNN \
 --pdb-dir benchmarks/jun_fos_realpose_internal_20261022 --out-dir $P
```

Then run official ProteinMPNN with `--pdb_path` to the matching deposited structure, `--pdb_path_chains` equal to the validated binder chain, `--fixed_positions_jsonl` from the generated family file, `--bias_by_res_jsonl` from V49 for the guided arm (omit it in the control), `--num_seq_per_target 4`, `--sampling_temp '0.2'`, `--seed 20261022`. The archived matching FASTA files from the actual runs are available in `generated_*/seqs/*.fa`.

## Next validation gate — genuinely computational de novo design

The next necessary independent check is to **predict each newly generated target–binder complex from the altered sequences**, without forcing the original binder docked pose, and compare an *equal design count* across arms. Methods such as Boltz-2/AlphaFold 3 can quantify confidence in the inter-chain geometry (inter-chain PAE, ipTM, contact geometry, clash score), backbone consistency, and potential off-target interactions. Scores must be evaluated blind to whether the sequence was V49-guided. Predicted confidence is a computational proxy, **not experimental affinity, expression, stability or binding success**.

A GPU capable of these multimer prediction runs was **not available locally in this session**: Windows PC reports Intel integrated graphics only, and the available WSL memory was limited. Consequently **no docking or independent complex prediction was run**, and no claimed improved multi-mutant binder from these FASTA sequences is validated. After computational validation, experimental tests remain necessary to claim real-world gains.

**Decision:** V49 can influence *actual in-family sequence generation* and improve **retrospective single-mutant ranking relative to ProteinMPNN alone**. No verified increase in de novo binder design success, and no proof that adding GATv2 or internal ESM-2 pathways improves the result. Preserve original negative results, the frozen final holdout, and other agents' branches.
