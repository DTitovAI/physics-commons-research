# Adversarial checks and prior results

## Scope

The [public question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10035) asks for every individual trajectory for arbitrary bounded vorticity in the stated class of vessels. A counterexample in a disk with one interior starting point suffices. The theorem supplies a large set of such choices. It does not address every vessel separately. Zero Taylor radius suffices to refute equality to any convergent time power series, even without having to test whether a positive-radius series represents its trajectory. The proof works with unforced Euler, the circular wall and one initial time.

## Closest sources checked

* [Drivas and Elgindi, Remark 2.7](https://arxiv.org/abs/2203.17221) and [Khesin, Misiołek and Shnirelman, Remark 6.2](https://arxiv.org/abs/2205.01143) describe the bounded-curl question.
* [Sueur, Theorem 1](https://arxiv.org/abs/1004.1718) proves smoothness and Gevrey bounds for the flow. These do not give analyticity at the bounded-curl endpoint.
* [Latocca and Zodji, Theorem 1.12, Propositions 7.1 and 7.2](https://arxiv.org/abs/2612.23978v1) already obtain a negative result on the torus. The use of a stationary four-patch configuration, a complex-time singularity and polynomial boundedness to pass to individual non-analytic paths is due to them. Their Section 7 invokes translation invariance, unavailable in the disk. For the vessel in this submission the new argument is the weighted disk transformation, polynomial extrapolation from many radii, and resulting exceptional-radius estimate. This is a domain extension of that work. The search did not locate this disk result. It is not a certification of priority.

The proof uses standard well-posedness and elliptic results, stated where used. The calculations of finite jet continuity are included to avoid importing a continuity assertion for periodic boundary conditions.

## Failure tests

1. **Merely small radii.** Smooth paths with positive radii tending to zero need not include any divergent path. The proof would fail if Section 2 were used alone. Section 4 rules out common bounds on a positive-measure set even over smooth data of size one. Section 5 passes to a single rough datum at each nonexceptional radius. It uses a countable union of exponential bounds, allowing arbitrary leading constants.
2. **Missing density factor.** An independent derivation starts with a test function in physical variables. After change of variables the vorticity measure is $(1-b^2)^2\eta\,dx\,dy$. Its weak transport identity is exactly the divergence equation. In scalar form the additional term is $-\eta\nabla A_b\cdot K\eta$. For initial $\eta=1$, $K1=Jz/2$, so at $z=iy$ the first derivative is $2by(1+b^2y^2)$, generally nonzero. Using scalar transport for $\eta$ would give zero. [The disk calculation](disk.py) requires this derivative to be nonzero as a polynomial.
3. **A possible hidden pole.** The inverse coordinate transform only enters after bounding the physical coefficients on the selected set. Its constant denominator $1-bp$ is bounded below on that set by $1-B$. For instance $h=(1-B)/(64m)$ works in Section 4. The interpolation itself is applied to pulled coefficients, which are polynomials. Interpolating the physical coefficients as functions of $b$ has no such justification.
4. **Wall and analytic continuation.** The harmonic remainder in the mixed derivative can change the bounded error in the angular velocity. It cannot cancel its unbounded logarithm. The real positive square in imaginary time is reached via the germ equations. At the exit the limit $P'=F(q)$ is strictly negative for fixed small initial $s$. Thus the blowup in $Q''$ is not an indeterminate product with zero. Neither an analytic continuation of the entire stream function through the axes nor a global choice of logarithm is used.
5. **Endpoint and norm.** No density of smooth functions in the sup norm of $L^\infty$ is used. Approximation at the cross only requires convergence in all finite $L^p$ with a common bound. The Banach-space ball in Section 5 need not be centered at a smooth function. Each finite polynomial identity passes to that ball by simultaneous approximation at a finite set of parameters.
6. **Cost of extrapolation.** Node spacings control the full factorials in the denominator. Dropping them would introduce superexponential loss. A zero node gives evaluation directly. The same argument works from any compact subset of positive measure, with a constant depending on that subset.

## Reproduction

Run the two commands in [checks.txt](checks.txt) from this directory. [check.py](check.py) uses SymPy for the transformed Jacobian, orientation, mixed derivative, sample div-curl recursions and rational interpolation tests. [disk.py](disk.py) implements Dirichlet Poisson inversion on monomials, with the harmonic extension of the boundary monomial subtracted explicitly. Both the Poisson equation and the wall trace are tested at every order. For the weighted density starting from one at label $2/7$ the computed position degrees through order four are 4, 8, 12, 16. At $b=0$ they recover the coefficients of rigid rotation in variable $it$.

These checks are internal. They test algebra and examples, without certifying the PDE estimates, the category argument or novelty. The project specifies expert verification.
