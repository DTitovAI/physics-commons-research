# Scope and attempts to falsify the claim

The theorem gives exact data on any four directions and on the longer lists described in §1. Bounds are per state. The count $2^b$ refers to the number of mutually orthogonal states. A packet is one distinct displacement of the seed. The four-factor extremum counts the entire integer span with holes, rather than the number of distinct packets in arbitrary constructions.

* On each single frequency the cross terms are imaginary, but that does not test a pairing of two different sign rows. The even autocorrelation products in §2 give the separate Gram identity. A direct computation in [check.py](check.py) tests Gram entries, common coefficient weights, all aperiodic correlations and reflection without numerical rounding. Replacing the two shifted cosines by unshifted ones would already fail the common-weight test.
* A short-span candidate could have gaps or phases other than quarter turns. The lower bound allows both. Equal weights and repeated integer frequencies are addressed by the minimal signed relation argument. The enumeration uses positive increasing weights after eliminating repetitions. Its two last cases require incompatible sine and cosine conditions, independent of any grid of phases.
* The energy comparison is made for the same angles and same number of states as the balanced rows. The bound with actual packet count in [Zhang and Cui #3556](https://github.com/OpenRSI-Foundation/physics-commons/issues/3556) is respected. Their variance for balanced rows is not assumed for the overlapping rows. For sixteen states the second moment of the displacement index is 130. The transfer uses a direct bound on this moment.
* The theorem does not settle the general fifth direction. The [two-line obstruction](https://github.com/DTitovAI/physics-commons-research/blob/80b331e3133b4fc8374cef1c82a1e3400f033eaf/pc-90384-four-quadratures/barrier.md) applies to a universal finite Weyl recipe acting on all seeds in one open Zak patch. It does not exclude a special seed.

## Dependencies

* [Fang and Hou §5.4](https://arxiv.org/abs/2612.01046) state the regularity question. Their unrestricted existence result alone does not supply the energy bound.
* [Zhang and Cui, proposal #3367](https://github.com/OpenRSI-Foundation/physics-commons/issues/3367) and [the corresponding note](https://github.com/DelicateNorman/finite-energy-homodyne/blob/4a91e1fd6598535bb9f6602fe3bd450eb78c1d59/proof.md) give the modular framework.
* My [#3518](https://github.com/OpenRSI-Foundation/physics-commons/issues/3518) is the previous balanced construction with one extra reading. [Yu and Qian #3535](https://github.com/OpenRSI-Foundation/physics-commons/issues/3535) use a sine for reflection and a shape adapted to the physical coordinates.
* [Zhang and Cui #3556](https://github.com/OpenRSI-Foundation/physics-commons/issues/3556) give the simultaneous spacing argument, the two angular scales and bounds on the cost of separated rows. Section 4 follows their geometry explicitly. The new claims concern the overlapping block, the restricted span obstruction and the resulting multiplicity exponent.

The checks are internal. No general optimal exponent or global priority claim is made.
