# Scope and checks

The [public question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90356) asks for all admissible domains. The new sufficient condition is the vanishing of a single complex Taylor coefficient. The domain need not have a center of symmetry. There is no assumption on how many higher harmonics occur.

## Comparisons

- [Zhang and Cui, proposal, §§3–5](https://github.com/DelicateNorman/wake-kick-bound/blob/a7c8bcca2fb4b9cf0bb0ac77f6db3464d9d4033b/proof.md) gave a rotating triangle comparison, strict inner bound through 161/200 and convex inner-level argument. Their complex-zero test and square-root concavity argument are inputs to the approach. Here the majorant is a square remainder with infinitely many terms. A moving preimage count replaces direct division by a monomial.
- [Zhang and Cui #3381](https://github.com/OpenRSI-Foundation/physics-commons/issues/3381) give a [contact argument](https://github.com/DelicateNorman/pc-90356-contact/blob/937e02688e1c885ee3a3f15b5d3deb134f59c439/submission/proof.md) for two terms, a sector test and a single nonzero residue class. Even spectra need not satisfy these conditions. For example, the comparison square has terms of degrees 4 and 8, along with higher multiples of four. A nonzero common residue for 4 and 8 is impossible.
- [My earlier #3624](https://github.com/OpenRSI-Foundation/physics-commons/issues/3624) proves the bound for up to three degrees, including spectra with a cubic term, by a [phase and lattice argument](https://github.com/DTitovAI/physics-commons-research/blob/cab8444f9d5cbce532b04e1782966f60087264a4/pc-90356-three-harmonics/proof.md). The conditions here and there are different. Together with that result, a violation would need a nonzero cubic term and at least three further terms.
- The Hessian estimate in §4 is classical. See the [Miranda–Talenti estimate discussed by Smears and Süli](https://people.maths.ox.ac.uk/suli/HJB_DG.pdf#page=6). The proof here derives the exact normalization by the boundary flux on inner levels.

## Internal tests and limits

1. A square coincident with its comparison domain is handled separately. At a nonsquare the order-four argument needs both signs, which follow from the vanishing mean. Counting boundary arcs alone cannot establish analytic subordination. Section 3 uses the absence of any extra complex zero and a simple-root count.
2. The map in §3 is defined without choosing a fourth root continuously. The auxiliary analytic equation uses the fourth power as its variable. Exact contact at the center of order greater than four would spoil the argument and is excluded by the four-sign test.
3. The Riemann map argument uses only real boundary data. The Hessian flux is evaluated on regular positive levels before exhaustion, so it never uses a normal or curvature at a corner of the given boundary.
4. Equation (3) alone loses too much at low frequencies. Combining it with (4) gives the multiplier test. The rational script tests the smallest relevant degrees and proves a tail bound without truncating the physical spectrum. The finite strip-series calculation in the technical record is only a numerical control.
5. The cubic restriction is essential to this argument. With a nonzero cubic term the divided analytic equation in §3 has a pole at zero and there need only be three positive boundary groups. The actual triangle has sum nine, so the strict improved constant cannot extend unchanged. A full resolution would require a different comparison or a deficit estimate depending on the cubic coefficient.

These checks are internal and the bibliography is selective. No global priority or independent expert verification is claimed.
