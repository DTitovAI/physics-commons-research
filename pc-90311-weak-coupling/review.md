# Sources, limitations and independent formulations of the checks

## Comparison

* [PC-90311](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90311) concerns global sharp counts. [H. C. Jung](https://doi.org/10.5281/zenodo.25340120), §5 asks the question and §3 supplies the collinear binary ghost argument. The [cleared intersection calculation of Zhang and Cui](https://github.com/DelicateNorman/collinear-lens-path/blob/f51820809d0120d351cf8115c835d8c78a1fa6d9/algebra.md) is used in [length.md](length.md).
* [Zhang and Cui, #2879](https://github.com/OpenRSI-Foundation/physics-commons/issues/2879) give [global intervals](https://github.com/DelicateNorman/collinear-lens-degree/tree/9f0e758f359dca7a30ab917e1933b86543d92855) of 40–52 and 155–189. Their [three-plane example](https://github.com/DelicateNorman/collinear-lens-degree/blob/9f0e758f359dca7a30ab917e1933b86543d92855/examples.md) places the 31 block first and shrinks the final binary together with the last coupling. Our 155 construction places the [same 31-image block](https://github.com/DelicateNorman/collinear-lens-path/blob/0005cad68b53dc98c9290078c060a5491476da43/mirror/cubic.md) last and holds all pole and mass data fixed as the first coupling goes to zero. Our upper bound in this regime includes isolated singular limits. We do not claim the global lower bound 155 as new.
* [Keeton, Lundberg and Perry](https://arxiv.org/abs/2302.11735), §§II–III give the small-coupling product construction. [Vats, record and abstract](https://zenodo.org/records/24862418) discuss block composition. We use no unverified result from that manuscript. For broader complex counts see [An](https://arxiv.org/abs/2610.25594). Products of distinct limiting image counts alone need not bound counts after a perturbation.
* [Khavinson and Neumann](https://arxiv.org/abs/math/0401188) use complex dynamics and harmonic index for the single-plane problem. [Kuznia and Lundberg, abstract](https://link.springer.com/article/10.1007/BF03321738) discuss $g+3$ for conjugated Blaschke products with an application to collinear point masses. The real-target distinct count is treated as background. We give the real-target length estimate directly. For a target off the line we charge critical points by half-plane and direction orbits, including multiple fixed points. [Milnor](https://arxiv.org/pdf/math/9201272), Theorem 6.6 and Corollary 7.10 give the critical point statements used here. [Liesen and Zur](https://arxiv.org/abs/1702.07593) give additional background on harmonic caustics.
* The binary length argument, box tests and the symmetric configuration are shared with the companion PC-90309 study. That study concerns paths at 31 images. Here the direct boxes for the 155 example verify the required roots without assuming the companion's new path results.

## Attempts to falsify the claims

1. A count of limiting roots without multiplicity fails as a proof. With poles at $\pm 1$ of masses $1/2$ and a real target zero, the doubled fixed equation has axial lengths $1,3,1$. [check.py](check.py) verifies this by cancelling the second iterate. The case of a neutral binary is included on the all-real branch of the length estimate.
2. At a nonreal target it would be invalid to charge a different critical point of the antiholomorphic map to every petal of the second iterate. Conjugate directions can share one. The index reduction and the orbit count give the same half-integer expression, which is always integral at each point. The proof needs the critical point of the second iterate or its first image, whichever is critical for the first map.
3. Excluding only identical pole lists would miss the ring at $d=2$, $A=1$, $B=4$, $C=2$ in §4. The symbolic check verifies the four full equations and the circle for the general family. Necessity uses the two distinct matching rules at poles of the two coordinates. Generic perturbation alone cannot bound splitting near the ring because a nonisolated zero has no isolating neighborhood for the local degree argument.
4. The different limits are intentional. Letting both couplings vanish takes the retained coupling outside a compact positive domain for either single-coupling result. The earlier shrinking binary also leaves the compact mass and spacing assumptions. A 40-image example at fixed coupling cannot contradict the 34 bound.
5. The constants in the upper existence statements are not estimated explicitly. We separately certify finite positive ranges of couplings for **lower** bounds by direct boxes in the full equations. The resulting lower bounds and the asymptotic upper bounds coincide on some sufficiently small common interval. No claim of an upper bound on every point up to the numerical cutoffs below is made.

## Additional finite witnesses

The boxes use exactly the three configurations of §6 of [the proof](proof.md), in that order. They certify at least 34 for $0\le\epsilon_2\le10^{-9}$, at least 155 for $0\le\epsilon_2\le10^{-16}$ with fixed $\epsilon_3=1/(d-1)$, and at least 125 for $0\le\epsilon_2,\epsilon_3\le10^{-22}$, respectively. The point zero is included as a mathematical limiting system. In each case the radius in the following test is $10^{-6}$. For the 155 case only, divide the last equation by $\epsilon_3$ to get the last row $(0,-1,d)$ with residues $33,21/5$. The first rows have diagonal one and superdiagonal minus one at the split, with the same rule for all rows in the other two split configurations.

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
