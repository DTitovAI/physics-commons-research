# Scope, related work and checks

## Prior results and dependence

* The [problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90309) asks about the full interlaced chamber. [Jung](https://doi.org/10.5281/zenodo.25340120), §§2, 3 and 5 provides examples, axial and off-diagonal counts and the global question.
* [Zhang and Cui, #2813](https://github.com/OpenRSI-Foundation/physics-commons/issues/2813) already give [the length calculation](https://github.com/DelicateNorman/collinear-lens-path/blob/f51820809d0120d351cf8115c835d8c78a1fa6d9/algebra.md), [the cubic](https://github.com/DelicateNorman/collinear-lens-path/blob/0005cad68b53dc98c9290078c060a5491476da43/mirror/cubic.md), [segments to the symmetric point](https://github.com/DelicateNorman/collinear-lens-path/blob/0005cad68b53dc98c9290078c060a5491476da43/mirror/lines.md) and a [general trace test](https://github.com/DelicateNorman/collinear-lens-path/tree/0005cad68b53dc98c9290078c060a5491476da43/mirror). We use their connection as a prior result. No assertion of independently recertifying their original segments is made.
* The contribution proposed here is to account for **all the other conjugate pairs** at fixed parameters by one univariate quartic with two signs, bound the number of intervals, exhibit a section with three of them and provide exact bypasses. Their two quartics for general parameters are in two variables. The new polynomial uses the exchange symmetry and the ratio of imaginary parts. The disconnected section goes beyond demonstrating nonconvexity with a single missing midpoint.
* In my earlier [PC-3063, §2](https://github.com/DTitovAI/physics-commons-research/blob/a5dd4f3b3e8fede3918eb2e4ae7a0102311b956b/pc-3063-readout-width/proof.md), trace moments and Vandermonde evaluation gave a spectral certificate. Here they implement the small weighted tests. The idea of eliminating variables only after restricting to a stratum also occurs in [PC-11107](https://github.com/DTitovAI/physics-commons-research/blob/422504472d6e8e39d8ca543bae64599e78761e6b/pc-11107-six-cubics/proof.md). The optical formulas are derived in this submission. Hermite forms, polynomial resultants and Bernstein tests are standard.
* The proof of the binary length bound and the real-coordinate box test also appear in the companion work on PC-90311. The questions, bounds and principal calculations are different.

## Tests designed to expose mistakes

1. Splitting by $u=0$ first is essential. Dividing through by $u$ on that set would lose the fixed cycles. In the other branch the Cramer numerators and the sign at $Bc$ exclude all vanishing factors that were cancelled. The symbolic tests retain the possibility $r=1$.
2. The signs are essential. For $a=5/2,e=5,m=86.2$, the samples $n=6.1,7.5$ lie in different internal gaps. Merely counting real roots would pass both. At the first the quartic sign fails and at the second the cubic height fails. Membership is checked both by the weighted trace test and by isolating roots and directly evaluating signs.
3. The count four is an upper bound. After the critical points split the intervals the branch through $Bc$ cannot use both sides of $N_Q=0$. Treating that branch as usable on both sides gives the weaker bound five. Whether four actually occurs remains open.
4. Every critical value used in the section tests has an exact rational enclosure. Checking only grid points could miss the entire narrow first interval. A path segment crossing a discriminant or leading-coefficient zero would fail the Bernstein test even if sampled roots looked satisfactory.
5. As a check separate from the polynomial reduction we verify 31 regular roots at $H$ and at $n=5.84,7,7.7$ in the original two-ray equations. Here $K$ has rows $(1,-1),(-1,d)$, radius $10^{-11}$ and $\eta=0$ in the test below. The 124 boxes concern four different configurations.

## Direct tests in ray coordinates

[boxes.py](boxes.py) uses only rational arithmetic from the Python standard library. Each row of [centers.json](centers.json) lists real and imaginary parts in ray order, multiplied by $10^{24}$ and rounded to integers. Each listed integer divided by $10^{24}$ is the exact center used. Approximate Newton searches provided candidates only. No assertion depends on completeness of those searches.

Write the full residual as $F(X)=KX-P(\bar X)$ in real coordinates, with $K$ acting identically on the two coordinates of each ray. At a centered displacement $(x,y)$ from a pole of mass $m$, the nonlinear residual contributes $-m(x,y)/(x^2+y^2)$, and its real derivative contributes
$$
 \frac{m}{(x^2+y^2)^2}
 \begin{pmatrix}x^2-y^2&2xy\\2xy&y^2-x^2\end{pmatrix}.
$$
Use the maximum absolute real coordinate norm and closed boxes of radius $r$. For a given pole let $b=\max(|x|,|y|)-r$ at the center. All tested $b$ are positive. Throughout the box the derivative changes by at most $4mr/b^3$ in induced norm. Indeed along a segment the scalar complex derivative coefficient changes by at most $2m\sqrt2 r/b^3$, and the row-sum norm introduces a further factor of at most $\sqrt2$. Let $L$ be the maximum over planes of the sums of $4m/b^3$ on a plane.

Let $F_0$ denote the reference residual at the indicated coupling limit and $J_0$ its derivative at the center $X_0$. If any couplings vary in $[0,\eta]$, their row perturbations are $\epsilon_i(z_i-z_{i-1})$. Let $\Delta$ be the maximum absolute real or imaginary component of these center differences over the affected rows. Use zero when no row varies. The resulting derivative changes by at most $2\eta$ in row-sum norm. The test uses exact elimination to invert $J_0$ and checks
$$
 \|J_0^{-1}\|_\infty
 \left(\frac{\|F_0(X_0)\|_\infty+\eta\Delta}{r}+Lr+2\eta\right)<1.
$$
This makes $X\mapsto X-J_0^{-1}F(X)$ a contraction into the box and guarantees invertibility of the perturbed derivative there by the Neumann series. Pairwise separation in the full vector suffices since the recursion determines the rest of the ray uniquely from its first entry. The [transcript](checks.txt) gives upper bounds rounded up to multiples of $10^{-6}$.
