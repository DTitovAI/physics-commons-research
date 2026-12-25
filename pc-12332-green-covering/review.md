# Internal review for PC-12332

## Shared estimates and possible failure modes

* **Sign of the variational inequality.** Rescale any competitor $f$ so that its $p$-mass under $\sigma$ equals one. Minimality of the energy then says that its geometric mean is at most that of $s$. Undoing the rescaling gives the logarithmic inequality in §1 with the displayed sign. A constant multiple of $s$ reduces (1) to $\log u\le u-1$. Multiplying both sides by $N$ puts the cost on the same scaled area as the local estimates.
* **Dependence on the divisor.** The underlying bundle need not be a tensor power of a fixed bundle. Curvature fixes the frame norm locally up to a harmonic function. The integration by parts and the fixed partition on the base surface give a lower bound on the adjoint uniform over all possible twists. In particular the error from the partition is $O(N^{-1/2})$ in the estimate of the norm, while the curvature term stays bounded below. No global trivialization is used.
* **Uniformity at the boundary of the cutoff.** Global Hölder applied directly to the mixed term would charge the whole $p$-mass $N$. A separate check uses Young's inequality with $d=|r-R|$. For $p>1$ write $|s|^{p-1}|u|=(|s|e^{-\alpha d/p})^{p-1}(|u|e^{\alpha(p-1)d/p})$. Its integral is at most a constant times $D_R$ by (7), since $\alpha(p-1)<\lambda$. For $p\le1$ the mixed term is unnecessary. The constants controlling the error are fixed before the ball radius is chosen.
* **Existence of a radius.** For a unit atom at $r>5$, integrating the annular weight against $e^{-\delta R}$ over $R\ge5$ gives
$$\frac{e^{-\delta r}-e^{-5\delta-\alpha(r-5)}}{\alpha-\delta}
+\frac{e^{-\delta r}}{\alpha+\delta}.$$
For an atom at $r\le5$ the result is $e^{-5\delta-\alpha(5-r)}/(\alpha+\delta)$. Both are at most $(3/\alpha)e^{-\delta\max(5,r)}$ when $0<\delta<\alpha/2$. Integration against the mass gives the required estimate including the junction $r=5$. The cutoff is applied only for a bounded radius.
* **Zeros and logarithms.** Negative moments are unnecessary for the maximum bound. At threshold $e^{-bj/2}$ the part of a shell where $s$ is tiny is bounded by (6). The random coefficient in §5 bounds the averaged log loss there by $\log 3$ pointwise away from the finite zero set. The worst possible tie in the scalar lower bound occurs at $h/s=4/3$. Exceptional phases have measure zero. No division at the zeros themselves is used.
* **Order of limits.** The exponent is fixed first. All cutoffs and the lower threshold on $N$ may depend on this exponent. The maximum estimate would not follow from comparing powers and logarithms uniformly down to exponent zero.

## Covering and scope

Every minimizer must be treated, including on nonsymmetric surfaces. The construction of a different well-spaced configuration would not address the question. There is no use of interpoint separation here. The integral of the absolute logarithm over a unit ball is uniformly controlled even near zeros, and the surface area in the argument is the scaled area.

As a sign and scaling check, in a zero-free flat disk the function $C-\pi r^2/2$ has Laplacian $-2\pi$. Against the bump $(1-r^2/R^2)_+^3$ one obtains $-\pi^2R^2/2$ by integrating either side. The constant term cancels. If the minus sign or the metric scaling were lost, the check would fail. The analytic proof uses an interior smooth bump, so no boundary measure or nodal term is present. The passage from a fixed chart to a global radius uses truncation and the compact diameter. The metric used for reporting distances may be any fixed smooth metric.

The numerical examples examine scalar inequalities and the local model. They do not verify the global extremal property. No optimal covering constant, lattice structure, or uniqueness is claimed. The comparisons concern the two cited papers and the catalogue. No independent priority or expert confirmation is assumed.
