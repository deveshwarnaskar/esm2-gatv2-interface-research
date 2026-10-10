# V28 KRAS Supplementary Table 4 result invalidation — 2026-10-10

**Status: INVALIDATED SOURCE-DIAGNOSTIC RESULT. Do not count as independent replication. Novelty claim: NONE. Protected final holdout untouched.**

After the score-blind overlap correction, the frozen six-partner Table 4 run produced an apparently strong ACST result. Immediate result inspection showed suspiciously identical behavior for distinct partner folds. A public source-integrity audit then found open issue `lehner-lab/krasddpcams#3` (opened 2026-03-25): Supplementary Table 4 reports exactly identical fitness and sigma values for `BindingPCA SOS1`, `BindingPCA DARPin K27`, and `BindingPCA DARPin K55` across all variants. The issue remains open with no author clarification at this checkpoint.

Because three nominal partner identities therefore share a duplicated outcome landscape in the published Table 4 file, the six-partner independence assumption of the preregistered V28 test is violated. The numerical Table 4 result must be preserved only as a compromised diagnostic and MUST NOT be used as evidence for ACST replication, superiority, or novelty.

No V28 threshold or architecture is changed in response. The clean correction is to use the paper's separate Supplementary Table 5 inferred partner-specific binding free-energy changes with its source-defined confidence flag, after a score-blind integrity audit confirms distinct partner values.
