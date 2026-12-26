# Internal adversarial review of PC-14997

**Quantifiers.** Fix any transcendental entire $f$ and admissible level $R$. For each $\delta$ a separate compact subset of the same $A_R$ is sufficient. There is no need for a uniform starting radius as $\delta\downarrow0$. The proof covers functions with slow or irregular growth, multiply connected wandering components, and functions having no tract on which the logarithm is globally defined.

## Attempt to break the local patch

1. **Jump directly at a maximum.** Right slopes can skip whole dyadic levels. Intervals for attained levels are still disjoint and monotone in order. Only a summable total width of end pieces is lost. The next choice of radius is always made in an interval of length one once the entire exceptional tail has smaller length. The landing disk has the needed radius even after the imaginary translation.
2. **A peak supported on a vanishing set.** The left displacement alone could be misleading in a patch containing zeros. Recheck with $V=\{z\in D_{1/4}:u(z)>-1/4\}$. Its area is at least $|D_{1/4}|/65$ by $u\le16$ and the submean inequality. For almost every line at height $y$ through $V$, the truncated function drops by at least $1/4$ between a point of $V$ and its translate two units left. The projection of $V$ has length at least $2|V|$. Hence the integral of the absolute horizontal derivative on the region above the cutoff is bounded below. Hölder and (3) prevent this derivative from concentrating on vanishing area. This recovers the needed input of (2).
3. **Near collisions of many zeros.** Jensen counts multiplicity. The discarded disks have total area at most a constant times $B^2/L$. The integral of each remaining inverse-square singularity is bounded by $2\pi\log(8L/(2B))$. Division by $L$ pays for the number of zeros, including repeats. The $L^1$ estimate on the harmonic remainder is valid also with zeros arbitrarily close to $D_5$ from outside.
4. **Rotation of the derivative.** The upper bound on the second derivative controls the full complex derivative on a convex disk. Subtract its central value before integrating. This prevents folding and gives both the lower distance estimate and the uniform image disk.

## Attempt to break the packing step

* Exponentiation could identify points from different translated children. At the root the entire set is in one small disk. Higher up the only relation needed is the pointwise conjugacy in (6), which survives every translation by $2\pi i j$.
* Siblings may have very different future sizes. A point outside the given prefix is separated by the **first** split. The distance estimate uses only ancestors common up to this split, followed by factors at most one along the path being tested.
* Large jumps allow one path to miss almost every prescribed scale. The small-ball estimate supplies infinitely many dyadic scales per point. For a fixed low-box set the sum over all dyadic scales of the exceptional masses is finite. This contradicts positive mass even when the scales vary from point to point. Taking the closure of a bounded set preserves its upper box dimension, for example by covering by closed balls. No Hausdorff lower bound follows from this argument.
* The child starts at $s'$ but the orbit lies at $\Re w'>s'-1$. The margin $4L-L/2$ before subtracting this unit is what makes iteration of the **same** real maximum modulus possible.

Run python3 -I -B check.py for finite checks of slope jumps, explicit multiple zeros, disk margins and strongly unequal scales. These examples and this internal review do not constitute external verification.
