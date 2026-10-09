# V19 sign-reversal identifiable distribution — 2026-10-09

**Status: CONDITIONAL ARCHITECTURE CANDIDATE. Algebraic identifiability gate pending/then required. Novelty claim: NONE. Original validation/final holdout remain SEALED.**

## Why V19 exists

The registration-residual family V12–V18 repeatedly failed to produce useful target-registration signal on native masked-residue reconstruction. In contrast, V8 established that same-mutation/different-partner IntAct data contain strong learnable partner-specific signal: its independent-partner scorer materially beat the partner-blind control, while the joint relational scorer did not improve over that established factorization.

Therefore V19 changes the **supervision/identifiability mechanism**, not another geometry-pooling function.

## Architecture

For design position `i`, amino acid `a`, binder/protein context `B`, and partner `p`:

`P_i(a | B,p) = softmax( log P0_i(a|B) + q_i(a|B) + r_i(a|B,p) )`

- `P0`: frozen target-free structural/sequence prior. ProteinMPNN or another frozen inverse-folding prior can be used when compatible structure exists; a frozen sequence prior can be used for sequence-only development, but the two settings must not be conflated.
- `q`: target-independent quality/fold residual.
- `r_p`: partner-specific residual over the same normalized 20-AA distribution.
- identifiability constraint: for every amino acid/logit channel, `mean_p r_i(a|B,p)=0` over the observed partner panel used by that training unit.

The primary supervision is **same-study, same-mutation cross-partner sign reversal**. For WT residue `w`, mutant `m`, increasing partner `p+`, and decreasing partner `p-`, define

`D(p) = log P_i(m|B,p) - log P_i(w|B,p)`.

Train only the ordinal constraint `D(p+) > D(p-)` with a predeclared margin/ranking loss. Do not fabricate quantitative kcal/mol values from IntAct qualitative labels.

## Identifiability claim to verify

Because mutant-vs-WT log odds are taken within one normalized distribution, the softmax log-partition cancels exactly. Taking the same mutation contrast across two partners then cancels `P0` and `q` exactly. The primary training signal therefore acts only on the partner-specific residual difference.

This is the key scientific distinction from V8's generic independent binary scorer: V19 is a normalized 20-AA inverse-folding distribution with an explicitly identifiable partner-specific residual, trained from within-study cross-partner sign reversals.

## What is not novel

Partner-conditioned mutation-effect prediction, target-aware sequence design, frozen priors plus residuals, 20-AA logits, mutation log-odds, pairwise ranking losses, and generic residual centering are all established ideas. PLM-interact, MIPPI, eSIG-Net, SynFit/JUN-bZIP, DSSA-PPI/PPIFormer, LOGICA and related methods are mandatory collision baselines.

The only potentially defensible narrow contribution is the **exact conjunction**: normalized inverse-folding distribution + explicit target-independent/partner-specific decomposition + partner-panel residual centering + same-study same-mutation sign-reversal supervision where the nuisance terms provably cancel from the primary contrast. This remains conditional until exact full-text/code prior-art audit and empirical evidence.

## Fast gate

1. Algebraic verifier must prove normalization, partner-independent gauge invariance and exact cancellation.
2. Do not require paired experimental complex structures for the first sequence-only signal gate; V7 already proved that requirement is too sparse.
3. Reuse the frozen family-separated V8 IntAct partitions; do **not** open its sealed confirmation partition for model selection.
4. Compare against V8's independent-partner scorer B as the mandatory capability control. V19 must demonstrate an incremental property tied to its normalized distribution/identifiability, not merely reproduce B's classification accuracy.
5. No novelty wording until exact-mechanism audit survives.

This is a candidate architecture freeze for rapid evaluation, not a claim that the project has already found a novel successful architecture.
