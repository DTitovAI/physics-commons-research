# Scope and adversarial checks

## Matching the question

* $\beta$ is fixed and positive. Constants can depend on it. $\alpha$ can be real and arbitrarily large. All derivative powers and kernel powers are defined with a holomorphic logarithm on a disk, using positive real values at the indicated centers. There is no integer restriction on $\alpha/\beta$.
* Every lower comparison starts with an arbitrary admissible polynomial. Every holomorphic competitor in the upper comparison can be approximated on the closed observation disk by polynomials after fixing its radius. Taking its expected cost is legitimate since each realized cost is at least the infimum.
* The lower limit in the hyperbolic observation radius is taken at each fixed field. The upper inequality holds for every observation radius. No joint scaling of field and radius is assumed. There is no claimed identification of the planar minimizing pattern.

## Tests of the critical steps

1. **Measure.** The observation measure is $\delta\,d\nu$, not invariant area. Direct polar integration gives $2\pi\log\cosh T$ inside a metric ball of radius $T$ at zero. Replacing this by the area $\pi\sinh^2 T$ would invalidate the fixed-width boundary removal. The angular mean in (4) keeps precisely the needed inequality direction for the weighted average.
2. **Kernel.** In the variable $y=\phi_z(t)$ one has $1-z\bar y=\delta(z)/(1+z\bar t)$. After cancellation, integrate $(1-|t|^2)^{2\lambda-2}$ against ordinary area. The power $2\lambda-1$ in (7) also follows by testing a constant function at zero. Numerical integration in the uncentered kernel tests nonintegral exponents and complex centers. A deliberate change to $2\lambda$ fails.
3. **Jumps across tiles.** The function before projection can jump even inside a unit ball. The submean estimate is applied to its individual holomorphic extensions, never to the assembled function. The margin in the sampling radius covers those extensions. Boundary points of the observation disk require full tiles outside the disk.
4. **Small exponents.** For $q<1$ a first-moment estimate on the sampled modulus is unavailable from (13). The bound is on the expected $q$th power of a local supremum before summing balls. The decay exponent in the summation is then multiplied by $q$. The volume growth exponent in the scaled metric decreases as $2/\sqrt\alpha$, so the required summability eventually holds for each fixed $q>0$.
5. **No circular rate input.** First deduce convergence from fixed planar radii in (5) and the uniform upper estimate (11). Return to (11) with a fixed large sampling disk only after that step, obtaining a separate planar error bound. No earlier rate theorem is used.
6. **Separate check of the disk limit on the plane.** For $A>R$ translate an almost optimal polynomial on the radius-$A$ disk by a center uniform in $D_{A-R}$, using the exponential in (12) without any curvature factor. Each resulting entire function is uniformly approximable on the smaller disk. Thus $P_R\le(1-R/A)^{-2}P_A$. Sending $A$ along its lower-limit sequence shows $\sup_R P_R=P$ independently.

These are internal checks. The computations do not establish the theorem by themselves. The field limit and uniformity in the observation radius require a proof review.
