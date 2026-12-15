# Literature and scope

- [OpenPhysics-Bench Problem 42](https://openrsi.foundation/openrsi-physics/#task-gluon-amplitude-slp) and the [OpenPhysics-Bench dataset](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench). Input, colour normalization and verification conventions. The statement, reference evaluator and checker were consulted under the dataset access terms. Literature cutoff 2026-11-03.
- [Del Duca, Dixon and Maltoni](https://arxiv.org/abs/hep-ph/9910563). Fixed-end colour decomposition and shuffle relations.
- [Dixon](https://arxiv.org/abs/hep-ph/9601359). Partial amplitudes and helicity conventions.
- [Cachazo, Svrcek and Witten](https://arxiv.org/abs/hep-th/0403047). MHV diagrams and tree evaluation with three minus helicities.
- [Currie, Gehrmann-De Ridder, Glover and Pires, Section 3](https://arxiv.org/pdf/1310.3993). The expansion using the three admissible partner orderings for each six-cycle is prior work. In this submission the new claims concern sparsity, its equality cases and exact product counts. The supplied code constructs the matrices directly from the commutators and shuffles.

## Comparison, outside the derivation

The public issue titles and reported operation counts were visible when selecting the topic. Later literature hits were excluded from derivation. The after-cutoff public comparisons below are provided for overlap disclosure only. I did not open or use published optimized programs, the prohibited repository, or copies of either.

- [12](https://github.com/OpenRSI-Foundation/physics-commons/issues/12), [40](https://github.com/OpenRSI-Foundation/physics-commons/issues/40), [844](https://github.com/OpenRSI-Foundation/physics-commons/issues/844) and [930](https://github.com/OpenRSI-Foundation/physics-commons/issues/930) concern overall circuit costs. The last reports 2,227 and 83 operations respectively. No improvement on either count is claimed.
- [158](https://github.com/OpenRSI-Foundation/physics-commons/issues/158) concerns sharp colour bounds for the MHV sector. The present lower bounds use all helicities and constrain constant symmetric contraction formulas. No MHV-only bound is claimed. [1108](https://github.com/OpenRSI-Foundation/physics-commons/issues/1108) is a separate problem proposal.
