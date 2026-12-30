# Internal audit of the planar claim

## Where an estimate might fail

* **Long segments.** Taking one rotation per path and summing unweighted intersected faces would lose two powers of the range. Section 4 uses one rotation per mesoscopic square and integrates the actual fractional occupancy before counting. Since all good charts agree on each segment up to lattice motions, a triangle's metric error has the same norm in every such count.
* **Cutoff bias.** In the oriented expression (13), the unweighted up-triangle fraction is one half. With weight $t$ it becomes $1/4-J(m)-J(n)+J(m+n)$, with $J(0)=0$ and $J(k)=1/(12k)$ otherwise. This follows by integrating on each subinterval of length $1/|k|$. It is generally different from $1/4$. Ignoring that effect near defects would leave a gap. The finite tests integrate the triangle membership directly and include segments lying on edges.
* **Normalization.** Uniform dilation by $1+\epsilon$ has $\tau_T=4\epsilon+O(\epsilon^2)$ and asymptotically two triangles per site. The discrete pressure coefficient $p/8$ gives exactly the required ordered derivative $p$ per site. The continuum derivative per site is $-2\lambda I$. Both checks would fail with a factor of two error.
* **Void sign.** Expanding the double material integral with a hole has contributions from both endpoints. The exact factor in (7) is $2\rho-\lambda$. A finite weighted check is included. Using a first moment of the absolute tail here would miss the distinction between the two exponents.
* **Possibility of vacuity.** A strictly repulsive remote tail could prevent binding. In (3) entire intervals of arbitrary length instead have negative energy. Cutting a large square tests a necessary inequality at every possible periodic subsequential limit, including multicell patterns selected at an exceptional point. The positive leading coefficient is $8c\sigma^2$ because each ordered pair has just one designated inner endpoint and the angular integral is 8.
* **Attainment versus spacing.** Only the reference comparison uses zero pressure. For Theorem 1 one first minimizes on the spacing interval and corrects by $H$. Theorem 2 states zero pressure as an explicit condition on the perturbation after a fixed change of units. Neither theorem imposes a density or lattice on the free configurations.

## Dependencies

Theorem 1 uses the cited defect control, including its analytic justification and interval certificate. Theorem 2 gives an independent narrow-well criterion, with a deliberately weak numerical threshold. Theorem 3 uses neither geometric rigidity nor a computer-assisted crystal bound. The claims concern two-dimensional families. No result for arbitrary stable potentials or a general three-dimensional Lennard–Jones ground state is asserted.

The exact checks concern identities and finite examples. The convergence and geometric estimates are written proofs. There is no independent external certification of these new arguments in this package.
