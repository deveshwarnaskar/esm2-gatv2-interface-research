# Architecture decision after independent and physical-control evidence

The 24-run development ranking did not transfer to 64 new post-release
families: intra-wide was +0.010310 NLL relative to frozen ESM-2, and the
trained source-cycle control differed by just −0.000623 (native minus
control). The score-blind 59-family shorter-domain sensitivity agrees. The
pose-wide point estimate is slightly favorable but its paired interval
includes zero. Official PST, an independently pretrained structural ESM-2
8M method using roughly 542,000 predicted structures, also differs little
on average from frozen ESM-2 on this endpoint and varies strongly by family.

V1–V4 physical-pose attempts failed their previous gates. V5 had zero Cα
matches and V6's 32 Cα matches all failed all-heavy-atom plausibility. There
is **no native-versus-valid-wrong-pose evidence**. Adding another pose graph
layer or scaling ESM on this basis would be an unjustified architecture
choice. The updated literature audit identifies PST, LM-Design, ESM-IF1,
ProteinMPNN and interface graph attention as prior mechanisms; no novelty
claim is supportable.

The domain-aware future curation requested 24 families and returned **18**
coordinate-qualified new families from 36 screened candidates. The failed
target and all rejection records are archived in
`results/post_release_future_20261001/`; its exploratory 18-family score
pass was specified only after the score-blind manifest was locked. The full
18-family table is in `results/post_release_future_20261001/analysis.md`:
intra-wide minus frozen ESM-2 was +0.008665 [−0.044312, +0.055533]; native
intra-wide minus trained source-cycle was −0.005203 [−0.016309, +0.005968];
pose-wide minus sequence-wide was −0.008490 [−0.050882, +0.033733]. The
post hoc 77-family sensitivity also includes zero for the native-cycle and
pose-sequence contrasts. This small sample cannot replace a powered
independent confirmation. The 64-family score and its shorter-domain
sensitivity remain the main evidence for this decision.

The paired per-family standard deviation was 0.086 NLL for intra-wide versus
frozen ESM-2 and 0.079 for pose-wide versus frozen ESM-2 on the 64 families.
Under an idealized independent-family normal approximation, a two-sided 5%
test with 80% power for a genuine 0.02 NLL mean effect would need roughly
**146 or 123 families**, respectively: `(1.96 + 0.84)^2 × sd² / 0.02²`.
These are rough planning figures, not prospective guarantees. The attempted
24-family cohort produced 18, a **data and feasibility checkpoint**, not a
powered final confirmation for a small effect.

The strongest next architecture work is contingent on new evidence:

1. Build more family-diverse train-derived data and a larger, domain/fold
   screened evaluation cohort. Do not train on the already scored 64 or the
   untouched original validation/final holdout.
2. Obtain independent docking or relaxed alternative poses, enforce all-atom
   clash and interface-balance gates before any model score, and define a
   native-versus-decoy ranking objective. Include target-sequence and geometry
   nulls with the same masks, parameter and compute budgets.
3. Only if that task has coverage and shows a pose-specific signal, train a
   target-conditioned architecture on ESM-2 8M. Compare frozen ESM-2,
   sequence-wide, native intrachain, source-cycle, pose-wide and a standard
   structural inverse-folding model. Report failures and family uncertainty.

The hosted curation run attempted the first prerequisite and documented its
shortfall. V5/V6 attempted the second and found no physically plausible
wrong-pose control. These failures are evidence to preserve, not a basis for
silently weakening the gates. No new architecture is selected from the
repeatedly used development set, the scored independent cohort, or the small
exploratory future set. Model size has not been shown to be the bottleneck.
