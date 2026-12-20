# Checks on the linear-density argument

[Original question and baseline](https://github.com/OpenRSI-Foundation/physics-commons/issues/3706) · [Zhang and Zhang, §§2, 3, 6.2 and Appendix A](https://arxiv.org/pdf/2611.40405v1) · [Edidin and Suresh, Theorem 1.1](https://arxiv.org/pdf/2307.06835v3).

The sparse theorem and the single-witness principle come from Zhang and Zhang. I use scaling of the largest admissible support as the comparison, not quantitative conditioning or global uniqueness. The generic-basis assumption of Edidin and Suresh is unavailable here. The prime case is an elementary consequence of the full-spark phenomenon for Fourier matrices, so I make no independent priority claim for that special case. The interval-minor and pattern argument is the main proposed contribution.

## Internal attempts to break the argument

* Both orientations use the very same variables. Hall alone cannot justify noncancellation. To check the winding argument, the program counts every minimizing matching per used row mask and tests uniqueness only on masks attaining the global minimum. The proof specifically uses a spare row. In a saturated square block, for example two oppositely oriented columns per start at every other position, no such inference from a spare row would be available.
* Reflection in a self-inverse coset need not be negation in the chosen coordinates. The test uses the order-15 subgroup of a factor of order 30, together with another factor of order two. Using the odd lift 1, inversion in its coset is shifted by minus one in the subgroup coordinates. An additional rank check uses the non-split order-16 subgroup in a factor of order 32. The proof never assumes that lifts can all be chosen self-inverse.
* The repeated-source tail is not a binomial tail with independent slots. The factor-of-two moment loss in §6 is compensated by the small number of reflected intervals of each length. Prefixes clipped by the anchor row interval use the guards and a separate estimate.
* Each direct modular full-rank computation certifies a nonzero integer minor for one witness, since every elimination pivot used is invertible. A failed trial would not establish singularity. None of the tests establishes the probabilistic limit.

There is no independent expert assessment or formal verification.
