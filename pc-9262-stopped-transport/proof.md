# A positive stopped transport formula for the fourth-order exponent

## Scope

[PC-9262](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9262) asks for a quantitative link between time-correlated two-dimensional carrier dynamics and passive scalar exponents. This **partial result** gives such a link for independent Gaussian stirring white in time. Only the **source** is white. The stationary incompressible carrier may be correlated arbitrarily in time. An observable in a larger state space is conserved up to an exit. A sum of its values determines the logarithmic exponent with an explicit error, without having to estimate correlations between different exit intervals.

The state is a signed tracer distribution together with the reversed carrier state. The stopped conserved functions are not asserted to be homogeneous four-point eigenfunctions of a tracer-only generator. No inertial-limit law of an actual Navier–Stokes ensemble or value of its exponent is assumed or proved by the finite tests.

## 1. Carrier experiment

Work on a two-dimensional periodic box, with smooth spatial velocity and sufficient regularity for the advection-diffusion evolution. A stationary Navier–Stokes ensemble with a fixed regularization is allowed. Write the forcing of the scalar as $\sum_{j=1}^b\sigma_j(x)dW^j_t$ for independent standard Brownian motions independent of the carrier. Use smooth mean-zero large-scale profiles, $\kappa>0$, and the stationary zero-mean scalar. Let $P_{b,a}$ propagate scalar data without source from time $a$ to time $b\ge a$. For a separation $r$ sample position and direction as in the task. Starting from $d_0=\delta_{x+re}-\delta_x$ put
$$
d_t=P_{0,-t}^{*}d_0,\qquad c_t=\|d_t\|_{\rm TV}/2,\qquad z_t=d_t/c_t .
$$
Here TV is the total mass of the variation measure. Thus $c_0=1$ and $z$ has positive and negative parts of mass one. Kill the process at zero mass. Each of the original two heat kernels is a molecular tracer law conditional on the complete carrier realization. Their difference can be transported as one signed distribution. Markov contraction makes $c_t$ nonincreasing. The adjoint evolves in elapsed backward time with the backward velocity and diffusion $\kappa$. It is the **conditional distribution**, not one randomly sampled tracer, that is normalized.

Let $X_t$ consist of $z_t$ and a sufficient carrier state in backward time. For a stationary two-sided Markov velocity one uses its stationary reversed process, including forcing variables if needed. More generally one can retain the observed carrier history in the backward experiment, using the conditional law of continuation. For the operator statements assume the augmented process has a consistent strong Markov realization at the stated exits. The pathwise estimates require only the two-parameter evolution. Weights compose multiplicatively by linearity. Reinitializing the signed distribution to mass two at time $t$ divides all subsequent masses by $c_t$.

For $q(z)=\sum_j|\int\sigma_j\,dz|^2$ define
$$
I=\int_0^\infty c_t^2 q(z_t)\,dt,\qquad S_4(r)=3\,\mathbb E I^2 . \tag{1}
$$
The equality follows by conditioning on the carrier and position. The scalar increment is centered Gaussian with variance $I$ by stochastic convolution. In particular the expectation is **outside** the square. Molecular tracer copies in a product share the carrier. Squaring after averaging over that carrier would generally miss intermittency.

The infinite time is harmless at fixed positive $\kappa$. At any $t_0>0$ the two densities are in $L^2$ and their difference has zero mass. With normalized spatial measure and first positive Laplacian frequency squared $\lambda_1$, energy decay and Cauchy–Schwarz give the computable tail
$$
0\le I-I_T\le
\frac{\sum_j\|\sigma_j\|_2^2}{2\kappa\lambda_1}
\|d_T\|_2^2,\qquad T\ge t_0>0, \tag{2}
$$
where $d_T$ now denotes its density. The density norm at time $t_0$ admits a velocity-independent bound. Indeed a unit nonnegative density $p$ has $|\widehat p|\le1$. Splitting its Fourier series at frequency $K\ge1$ gives $\|p\|_2^2\le C K^2+K^{-2}\|\nabla p\|_2^2$. For large $y=\|p\|_2^2$ choose $K^2=y/(2C)$, so $y'=-2\kappa\|\nabla p\|_2^2\le-c\kappa y^2$. Approximation of point masses gives the bound. At early times use $q(z_t)\le4\sum_j\|\sigma_j\|_\infty^2$. Consequently the $L^2$ norm of the right side of (2) times $\sqrt3$ bounds the error in $\sqrt{S_4}$. The constants can deteriorate as diffusivity vanishes.

## 2. Stopped statistical zero modes

Fix increasing levels $a_1,\ldots,a_N$. For example use a fixed forcing length $L$ and take successively doubled separations from $r$ up to $L$. A useful size is $b(z)=W_1(z^+,z^-)$ with the periodic distance. Equivalently use its Lipschitz dual. It starts at $r$ for a short dipole. Then $q(z)\le (\sum_j{\rm Lip}(\sigma_j)^2)b(z)^2$. Another choice which involves no transport optimization is $b(z)=\sqrt{q(z)}$ with levels measured in forcing units. Zeros of $q$ need not correspond to a vanishing tracer difference. Choose increasing thresholds above the starting size or record already attained thresholds at time zero.

Let $\tau_i$ be first entrance into $b\ge a_i$ before killing, $\tau_0=0,\ \tau_{N+1}=\infty$. Never reached levels have infinite entrance times. Assume continuous sizes up to killing, or count simultaneous crossings at the same time. For a terminal test $f$ define
$$
K_i f(X)=\mathbb E_X[{\bf1}_{\tau_i<\infty}\,c_{\tau_i}^4 f(X_{\tau_i})] .
$$
The process starts with normalized mass. Before this exit the conditional mean of its terminal value is $c_t^4 K_i f(X_t)$, stopped at the exit and zero after killing without exit. Thus this is a statistical zero mode of **unforced** tracer transport up to the boundary, with homogeneity degree four in the unnormalized signed input. The claim follows directly by conditioning on the carrier and the current normalized distribution. For nonnegative integrable terminal values use conditional expectations, including the zero payoff at nonexit. It is not necessary to assume that exit occurs almost surely.

Write $K_{j\to i}$ for the same expectation on restart at an earlier level. The tower property gives $K_i=K_j K_{j\to i}$ for $0<j<i$. In particular the direct transfer and the two consecutive transfers are identical with the full state and weight. A projection onto a few scalar multipliers need not preserve this identity.

## 3. Which zero modes to measure

For each $i=0,\ldots,N$ define
$$
I_i=\int_{\tau_i}^{\tau_{i+1}} c_t^2 q(z_t)\,dt,\qquad
g_i(X)=\mathbb E_X\left[\left(\int_0^{\tau_{i+1}} c_t^2 q(z_t)\,dt\right)^2\right].
$$
The latter experiment starts afresh from a unit-normalized entry state and uses the next threshold, or all remaining time for $i=N$. Set empty intervals to zero. In particular the cost **before** a failed exit is retained. Let $K_0$ be identity and let $\mathbb E_{\rm init}$ average the initial distribution. Then
$$
A_i=\mathbb E_{\rm init}K_i g_i=\mathbb E I_i^2,\qquad
3\sum_{i=0}^N A_i\ \le S_4(r)\ \le
3\left(\sum_{i=0}^N\sqrt{A_i}\right)^2\ \le 3(N+1)\sum_{i=0}^N A_i. \tag{3}
$$
The first equality uses the fourth-power entrance weight. The lower bound drops positive cross terms of (1), the middle bound uses the triangle inequality in $L^2$, and the last uses finite Cauchy–Schwarz. In particular the index zero term is an explicit local source term and must not be interpreted as a nontrivial harmonic mode. The remaining terms are stopped harmonic extensions of costs measured one interval at a time. Exact transport of the full accumulated cost is an independent way to check the bracket.

In nondimensional units write $x=r/L<1$ and use a fixed reference fourth moment $B>0$. For $A=\sum A_i>0$,
$$
0\le
\frac{\log(3 A/B)}{\log x}-\frac{\log(S_4/B)}{\log x}
\le \frac{\log(N+1)}{|\log x|}. \tag{4}
$$
This is an exponent bound without a statistical independence approximation between levels. Along an inertial sequence with $x\to0$, $N=O(1+|\log x|)$ and consistent reference normalization, the two slopes from the reference have the same limsup and liminf. The exponent exists for one exactly when it exists for the other. The error in (4) is **not** an error for adjacent-level local slopes. At fixed $\kappa$ a limit below the diffusive cutoff is not an inertial-range measurement. Formula (4) applies also to joint limits, provided one actually stays in the stated cascade overlap. Statistical estimation error is separate.

### When a terminal survival exponent suffices

Here is a stronger but conditional test using only one terminal level and bounds on intermediate residence. Rescale $L=1$. Take $r=2^{-N}$, $a_i=2^i r$ for $i\ge1$, $a_0=r$, and the geometric size above. Let
$$
w_i=\mathbb E[{\bf1}_{\tau_i<\infty} c_{\tau_i}^4],\quad
D_i=\int_{\tau_i}^{\tau_{i+1}}(c_t/c_{\tau_i})^2dt
$$
on entrance and zero otherwise. Suppose uniformly along the sequence

* $w_i\le C(r/a_i)^\gamma$ for $0\le i\le N$, $w_N\ge c r^\gamma$,
* $\mathbb E[{\bf1}_{\tau_i<\infty}c_{\tau_i}^4 D_i^2]\le C w_i a_i^{2h}$ for $i<N$, with $\gamma<4+2h$,
* $c w_N\le A_N\le C w_N$ and the forcing Lipschitz constant is uniformly bounded.

All of these are tests on the carrier experiment. In particular the terminal lower bound is a visibility condition, not a consequence of geometric exit. Then $S_4(r)\asymp r^\gamma$. Indeed $A_i\le C a_i^{4+2h}w_i$ for $i<N$. In the middle bound of (3) the resulting sum divided by $r^{\gamma/2}$ is geometric with positive exponent $2+h-\gamma/2$. The last term gives the matching lower bound. No assertion is made that the three tests hold for the inverse cascade. At zero diffusivity noncoalescing deterministic tracer pairs can have $c_t=1$ forever. The terminal shortcut can then fail badly.

## 4. A Navier–Stokes memory control

On the $2\pi$ torus take the two steady shear velocities $u=(\pm U\sin y,0)$ with equal probability, maintained by the corresponding viscous compensation. Use a white scalar source with profile $\sin x$, zero initial scalar, and a dipole between $(0,\pm\rho)$, $\sin\rho\ne0$. For a short observation history of length $2h$, compare a fixed carrier sign throughout with independent signs on its two halves. The latter is a deliberately altered experiment.

For a backward sign path $\sigma(t)$ the transported source difference has leading term
$$
-2U\sin\rho\int_0^t\sigma(v)\,dv+O(h^2).
$$
Indeed the initial Laplacian term vanishes at the two points. One application of the backward generator gives the drift term, and a second application to smooth functions bounds the remainder uniformly over the two segments. Integrating the square in (1) gives leading variance $(2U\sin\rho)^2h^3$ times $8/3$ for a constant sign and $2/3$ for a sign flip, with $O(h^4)$ remainder. Consequently
$$
\lim_{h\downarrow0} S_4^{\rm reset}/S_4^{\rm fixed}
=\tfrac12[1+(2/8)^2]=17/32.
$$
This is a finite-time control on the joint carrier law. It is not an inverse-cascade prediction, and it does not show that every possible state reduction fails. See [numerical checks and prior work](review.md) for a forced two-dimensional example and the precise limits.
