# V14 exact collision update — 2026-10-08

**Status: novelty claim NONE. This update narrows the surviving claim; it does not alter any frozen V14 outcome or threshold.**

A fresh exact-mechanism search after the V14 implementation found a particularly important older collision that must be explicit in any paper claim.

## Direct capability collision: structure-conditioned amino-acid couplings

Holland & Grigoryan, *Protein Science* 2022, DOI `10.1002/pro.4280`, construct **structure-conditioned coupling energies**: 20 x 20 amino-acid-pair preference matrices whose values depend on the detailed geometry of the interacting backbone fragments. The paper explicitly studies how contact geometry changes pairwise sequence preference and compares these geometry-conditioned couplings with experimental coupling energies.

This means V14 cannot claim as new any of the following:

- candidate-amino-acid preference conditioned on the identity/type of an interacting residue;
- amino-acid pair preference conditioned on contact geometry;
- a three-variable scientific dependence of amino-acid choice, partner residue identity and local contact geometry;
- removing/adjusting marginal amino-acid effects to isolate a coupling term in general.

Holland & Grigoryan are not a neural target-conditioned inverse-folding generator and do not implement the exact V14 tensor-centering branch. But they occupy the broad mechanistic interpretation that V14 initially risked treating as distinctive.

## Other close occupied mechanisms

- TERMinator / COORDinator and later Caliby-style methods generate structure-conditioned Potts fields/couplings for sequence design.
- LigandMPNN conditions amino-acid sequence generation on local context atoms and their geometry.
- CARBonAra and learned-potential inverse-folding methods map local geometric environments to amino-acid preference distributions.
- AgForce uses antigen conditioning, gated/cross-attention mechanisms and a mixture sequence head specifically to avoid antigen blindness.
- ProDualNet and Odin-Multi occupy multi-target/partner-conditioned sequence design.

None of these, in the bounded inspected set, was found to implement the exact V14 internal rule: construct a candidate-AA x target-feature x geometry-slot tensor, subtract every lower-order component by exact three-axis centering, pool only the observed registration, and add only that purified vector to a separate frozen base logit path.

## Updated originality boundary

The only composition-level distinction still under consideration is therefore the **explicit purified three-axis registration operator inside the amino-acid logit path**. Generic three-way interactions, geometry-conditioned residue couplings, tensor/ANOVA centering, target-conditioned sequence design and logit correction are all excluded from any novelty statement.

Absence of an identical inspected implementation is not proof of worldwide historical novelty. V14 must also show empirical usefulness beyond a matched standard adapter before the composition deserves promotion.
