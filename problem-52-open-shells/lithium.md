# The remaining three-electron comparison at nuclear charge three

The present proof gives two explicit sufficient targets for the missing case. Write the energies in hartrees. Direct calculation of a lower bound for the two-electron energy and a variational upper bound for the three-electron energy gives
$$
2E_3(3)-E_2(3)<-7.668678.
$$
It follows that a lower bound of $-7.668678$ for the four-electron lithium ion would suffice for $D_3(3)>0$. The existing proof of binding of this ion supplies a variational upper bound. Its Section 6 also bounds the neutral three-electron energy from below. The latter controls a different energy in a different direction in the present comparison. [Shelley, Yang and Tartakovsky](https://hexagonmath.org/pdf/2611.00325v1)

Applying the [four-electron comparison](screened.md) directly at $Z=3$ gives $E_4(3)\ge-7.7445$ and $D_3(3)>-0.075822$. These lower bounds do not establish the sign of $D_3(3)$. The configuration pairs are $(2,2),(2,3),(3,3)$ with the same two-coordinate trial family as at $Z=4$. Use $\tau=13/8$, $t=8$, $r=4$. The largest complementary free binding sum is that of the $(2,4)$ pair, and the corresponding resolvent denominator is strictly positive. The code checks every remaining matrix inequality.

Alternatively, one can work on neutral beryllium. For any fixed particle number the function $b_N(Z)=\sqrt{-E_N(Z)}$ is convex. Indeed a normalized trial state with kinetic expectation $T$, unit-charge attraction magnitude $V$ and repulsion $W$ has optimal energy under dilation $-(ZV-W)_+^2/(4T)$. The supremum of $(ZV-W)_+/(2\sqrt T)$ over these states is convex in $Z$. This also works for infima at a dissociation threshold. [Hofacker, remark following Lemma 4.1](https://arxiv.org/html/2610.34480v1)

Thus $b_4(3)\le[b_4(2)+b_4(4)]/2$. Using the cited helium bound $E_4(2)\ge-2.903725$, a proof that $E_4(4)\ge-14.70$ would give $D_3(3)>0.00106844$ hartree. This is a conditional implication. The beryllium value established by our replay, $-14.985$, is sufficient for $D_3(4)>0$ and insufficient for this implication. Modern beryllium computations give very accurate estimates. For instance, the lower estimate of Rontó et al. in Table II uses a higher eigenvalue estimated from a reference value as explained in Section III.B. We do not use that estimate as an unrestricted spectral lower bound. [Rontó et al.](https://arxiv.org/pdf/2301.02827)

The arithmetic and the two- and three-electron trials can be checked with `python -B verify_lithium.py`. It rounds the square roots upwards by integer multiplication and takes the energy quotient in the variational direction. [Rational replay](verify_lithium.py) · [Coefficients](lithium.json)
