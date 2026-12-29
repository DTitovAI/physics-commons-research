# Internal challenges and scope of the method

## Different evaluations

1. [Main certificate](check.py). The primary calculation uses the joint estimate in Section 4, exact rational tests and directed interval rounding. It passed 1,362 order boxes, including five with both larger orders unbounded.
2. [Changed subdivision and control](stress.py). Using a scale of $10^{20}$ instead of $10^{22}$ and splitting the unbounded tails differently gives 1,339 boxes covering the same ranges. The control at $(4,100000,100000)$ passes with the pair charge, and fails for the same proposed weights and search procedure after disabling it. This does not rule out every other technique. The old difficult example $(12,12,100000)$ passes. There are also 80,970 ordinary floating-point spot checks for the unaligned-corner bound. The analytic argument is in Section 4.
3. [Secondary calculation](crosscheck.py). For 267 concrete profiles the second evaluator takes the proposed potentials and slopes from the first program but recomputes the geometry with the angle sum in $\cosh t$, using Arb at 205 bits. It constructs both possible weights for each grouped order. It checks the constraints again using direct angular costs and subdivision between the two individual minimizers. On each subinterval one cost is bounded by its value at the left endpoint, the other by its value at the right endpoint. This avoids both the fixed-point enclosure and the Jensen estimate. Of 8,658 non-target corner triples, 1,517 used the joint bound to pass the tested comparisons. This is a finite test using shared proposals. Only the primary proof covers the infinite ranges.

In the main argument the potentially dangerous cases include empty cells, a site exterior to its cell, very high valence, grouped orders that are far apart, and optima at zero. Respectively they are treated by the strict second test (3), the offset in (5), the affine inequalities of Section 6, an enclosure for both orders independent of their ratio, and the positive part in (6) and (9).

## Why the triangle family needs more information

Here is a limitation of the **particular sufficient conditions**, demonstrable even before numerical optimization of the coefficients. We restrict to $p=3$, $q=r=N$ with $N$ even and at least 14. Use the separate-order rule with $D=d_N-W_N\pi/N$ and $W_N=C_N/(1+U^2)$, a potential $\beta$ at order 3, and the same weight $W$ and constant $c$ for all marked cells of order 3 with four sides. We allow arbitrary $W>0$ and $\alpha\ge0$. By (3),
$$
 4c\le3(d_3+\beta)+D-\pi W-6\alpha.
$$

Consider local corner data at full radius $L_i=C_i$. A marked corner will be denoted by $M$ and an ordinary large corner by $N$. We require only the trivalent turn sum, aligned inclination relations and shared projections at each vertex. We intentionally drop polygon closure for the moment.

* At one $MMM$ vertex give every inclination value $\pi/6$. Each marked corner has $\psi=g=g_{C_3}(\pi/6)$.
* Put $u=(2\pi-3g)/5$, $A=\arctan(C_3\tan u)$, $B'=\arcsin(a_3\sin A/a_N)$ and $F=H-A-B'$.
* At five $MNN$ vertices use inclinations $(A,A)$ for the marked corner, $(B',F)$ and $(F,B')$ for the two others, matching $A$ to $B'$ and $F$ to $F$. Then each marked $\psi=u$. The large turns together contribute $g_{C_N}(B')+g_{C_N}(F)$ in the site charts. All projections match and the half exterior turns sum to $H$ at each vertex.

On these data the eight marked chart turns total $2\pi$. The total of (4), left minus right, over the six vertices is at most
$$
 W_N\left(5[g_{C_N}(B')+g_{C_N}(F)]-\frac{12\pi}{N}\right)-9\alpha.
$$
Indeed the marked contribution before subtracting the $y$ terms is $2\pi W+8c$ and the large constant term is $10D$. The six right sides sum to $6\beta-3\alpha$. Use the displayed constraint on $c$ and $d_3+2d_N=H$.

[limit.py](limit.py) shows that this upper bound is less than $-1/1000$ even at $\alpha=0$, uniformly on $0\le\sin^2(\pi/N)\le\sin^2(\pi/14)$ using 7,907 intervals. The endpoint zero is a continuous extension. To avoid infinite factors it evaluates $C_Ng_{C_N}(F)=\tan F\,\mathrm{rel}(b_N\tan^2 F)$, likewise for $B'$, and $C_N\pi/N=\sqrt{s_N+U^2}\,(\pi/N)/\sin(\pi/N)$. It verifies positivity of the inclinations and the strict inequalities below.

This rules out proving (4) on **all such local data** with that coefficient scheme. It gives no movable covering. Indeed $g<\pi/4<u$ and
$$
 2g+2u<\pi<g+3u.
$$
No group of four marked corners from these two values can sum to $\pi$. Requiring that identity on each individual cell immediately rejects the example. The same data are allowed if one keeps only a total over the two cells. A future comparison could enforce the per-cell constraint and the two endpoints of each side simultaneously. This test alone does not control the other possible choices of inclinations or resolve the triangle case.
