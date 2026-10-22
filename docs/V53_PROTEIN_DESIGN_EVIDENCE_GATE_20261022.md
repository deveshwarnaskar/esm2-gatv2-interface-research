# V53: Protein-design evidence gate (2026-10-22)

## Aim
Evaluate whether evidence-conditioned internal ESM-2/GATv2 representations improve **held-out sequence-design predictions**, not merely change logits. V52 is a software baseline, not an established design improvement.

## Locked controls
- Preserve V49 and V52 exactly, all negative results, PR #5/#6, and the original sealed final holdout.
- Use only existing public, non-sensitive benchmark datasets with documented sequence/structure/measurement provenance.
- Freeze train/validation/test splits before choosing any parameters; split by homologous family or structural cluster, not by random mutation row.
- Do not infer missing experimental effects from docking scores or synthetic panels.

## Baselines (equal data and compute budget)
1. Pretrained ESM-2 8M sequence-only token prediction.
2. Original interface ESM-2/GATv2 (no response channel).
3. V52 contact-specific response adapter with source-only evidence.
4. Matched late-fusion response adapter, when the same measured evidence is available.
5. Published design baseline with verified compatible task and evaluation protocol.

## Predeclared outcomes
- Primary: held-out masked-token NLL and recovery on fixed-backbone structures with strictly aligned residue masks.
- Secondary: per-family bootstrap confidence intervals, position-level contact versus noncontact stratification, calibration, and inference cost.
- Mechanism: native versus shuffled/misregistered contact graph; no-evidence versus true-evidence intervention.
- Design claims: only after a separate prospective or independently measured sequence-design benchmark, not from NLL alone.
- Report all failed comparisons and exact source hashes. No publication/novelty claim from software tests.

## Current checkpoint
- V52 focused 14 tests and combined V49/V52 21 tests passed on WSL using the existing environments (2026-10-22).
- No independent biological improvement demonstrated; no design-quality benchmark executed yet.
- Original V52 audit documents 5 real validation complexes but synthetic response values. They cannot support a measured-response gain.

## Next data gate
Confirm an eligible non-sensitive dataset with paired structure, sequence, target context and experimental mutation outcomes. If unavailable, perform only the sequence/structure baseline benchmark and explicitly label it as not validating V49-conditioned design.
