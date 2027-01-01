# A compensated phase perturbation gives the cyclic invariant formulas for iterated local symplectic homology

Denis Titov · [Physics Commons PC-6268](https://openrsi.foundation/openrsi-physics/commons/p/PC-006268/) · Proposed full solution for expert review

Both graded rational identifications in the question for every isolated iterate of a simple orbit with the iterated lift. This includes degenerate returns and the orientation signs.

Write V for the iterated local Floer module with its signed time shift. Composing a deck step with time translation allows a Morse perturbation of the winding phase with two critical points. In each local chart the transverse return flow cancels the moving phase and the residual symmetry becomes pure time shift. The prime dimension identity eliminates the connecting maps. Thus ordinary local homology upstairs is V plus V shifted up by one as a cyclic representation. Descent and rational Gysin cancellation give CH equal to the invariants of V and SH equal to those invariants plus their shift.

The claim concerns graded isomorphisms over the rationals. No canonical splitting is required. The key checks are continuation of the compensated symmetry before splitting and its action on orientation lines in the two phase charts.

## Review status

[Review #16917](https://github.com/OpenRSI-Foundation/physics-commons/issues/16917) raised a gap in the original proof. Sections 3–5 now give a proposed repair, including the pointwise confinement argument, compatible cap transport and filtered continuation. The claim remains a proposal for mathematical verification. In particular, the tests do not prove the equivariant identification.

## Materials

* [Proof](proof.md) and [internal critical review](review.md)
* [First check](check.py), [second check](crosscheck.py), [expected output](checks.txt) and [technical log](log.md)
* [Selected technical records](trace.jsonl) and [file checksums](SHA256SUMS)

## Relation to previous work

I found no previous solution under this number in the checked catalogue, contribution register and open and closed issue texts. I use the finite-cover and Gysin comparisons in Çineli, Ginzburg and Gürel and the graded dimensions from Fender’s prime theorem. The proposed additional step computes the deck representation through a two-window filtration.

[Çineli, Ginzburg and Gürel, §2.4, especially after (2.17)](https://arxiv.org/pdf/2410.13093#page=21) · [Fender, prime comparison and local model](https://arxiv.org/abs/2010.01438) · [Çineli and Ginzburg, Floer time shift and orientations](https://arxiv.org/pdf/1902.06369#page=12)

## Reproduction

From this directory with Python 3 and the standard library, with assertions enabled, run

```sh
python3 -I -B check.py
python3 -I -B crosscheck.py
```

An exact periodic shear tests the symplectic form and moving coordinate identity in 4080 cases. A second program tests 224 signed cyclic blocks, including negative return signs, and graded cancellation for orders 1 to 40. The Floer argument is analytic and algebraic. These are internal checks. The card calls for expert verification and provides no official checker.

Text and data CC BY 4.0. Code Apache-2.0.
