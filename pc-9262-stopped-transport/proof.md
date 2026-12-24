# Exact interval bounds for the passive-scalar fourth moment and conditional stopped zero modes

## Scope

**Partial result for [PC-9262](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9262).** For a smooth stationary incompressible carrier at fixed regularization, positive diffusivity and independent white-in-time Gaussian scalar forcing, this gives an exact decomposition of the conditional variance and bounds on the fourth moment. The carrier can have memory. Calculating the turbulent exponent from independently available carrier statistics remains open.

For $0<x=r/L<1$ and positive moments the fixed-reference slope gap is at most $\log(N+1)/|\log x|$. This estimates the loss in the bracket only. No cheaper evaluation of the interval costs, verification of the terminal survival, residence and visibility conditions for a turbulent carrier, or independent prediction of its exponent is supplied.

The stopped zero modes and the formula $A_i=\mathbb E_{\rm init}K_i g_i$ both assume the strong Markov property at exit times for the normalized signed distribution together with a sufficient reversed carrier state or history. They are conditional statements on the enlarged state, not assertions about homogeneous four-tracer eigenfunctions. Equations (1)–(4) with the direct definition $A_i=\mathbb E[I_i^2]$ do not need this hypothesis.

## 1. Carrier experiment

Work on a two-dimensional periodic box, with smooth spatial velocity and sufficient regularity for the advection-diffusion evolution. A stationary Navier–Stokes ensemble with a fixed regularization is allowed. Write the forcing of the scalar as $\sum_{j=1}^b\sigma_j(x)dW^j_t$ for independent standard Brownian motions independent of the carrier. Use smooth mean-zero large-scale profiles, $\kappa>0$, and the stationary zero-mean scalar. Let $P_{b,a}$ propagate scalar data without source from time $a$ to time $b\ge a$. For a separation $r$ sample position and direction as in the task. Starting from $d_0=\delta_{x+re}-\delta_x$ put
$$
d_t=P_{0,-t}^{*}d_0,\qquad c_t=\|d_t\|_{\rm TV}/2,\qquad z_t=d_t/c_t .
$$
Here TV is the total mass of the variation measure. Thus $c_0=1$ and $z$ has positive and negative parts of mass one. Kill the process at zero mass. Each of the original two heat kernels is a molecular tracer law conditional on the complete carrier realization. Their difference can be transported as one signed distribution. Markov contraction makes $c_t$ nonincreasing. The adjoint evolves in elapsed backward time with the backward velocity and diffusion $\kappa$. It is the **conditional distribution**, not one randomly sampled tracer, that is normalized.

Let $X_t$ consist of $z_t$ and the reversed carrier state or a sufficient observed history, including the clock and forcing variables if needed. The signed evolution is linear. On a continuing path, reinitializing at a time $s$ of positive mass with $z_s$ replaces all later masses $c_{s+v}$ by $c_{s+v}/c_s$. This pathwise identity says nothing about the conditional law of the continuation.

**Restart hypothesis (H).** Use the filtration of observations in elapsed backward time. Assume $X$ has a strong Markov realization, in particular at the first entrances below, which must be stopping times. On finite entrance before killing, the conditional law of the subsequent normalized states and relative masses, given all observations so far, is the unit-mass law started at the entrance state. We require this also at deterministic times before an exit. The relative masses are computed by the same signed propagation from that state. Use an absorbing cemetery state after killing. Including history in the notation is not a proof of (H) for a given time-correlated carrier.

For $q(z)=\sum_j|\int\sigma_j\,dz|^2$ define
$$
I=\int_0^\infty c_t^2 q(z_t)\,dt,\qquad S_4(r)=3\,\mathbb E I^2 . \tag{1}
$$
The equality follows by conditioning on the carrier, position and direction. The scalar increment is centered Gaussian with variance $I$ by stochastic convolution. In particular the expectation is **outside** the square. Molecular tracer copies in a product share the carrier. Squaring after averaging over that carrier would generally miss intermittency.

The infinite time is harmless at fixed positive $\kappa$. At any $t_0>0$ the two densities are in $L^2$ and their difference has zero mass. With normalized spatial measure and first positive Laplacian frequency squared $\lambda_1$, energy decay and Cauchy–Schwarz give the computable tail
$$
0\le I-I_T\le
\frac{\sum_j\|\sigma_j\|_2^2}{2\kappa\lambda_1}
\|d_T\|_2^2,\qquad T\ge t_0>0, \tag{2}
$$
where $d_T$ now denotes its density. The density norm at time $t_0$ admits a velocity-independent bound. Indeed a unit nonnegative density $p$ has $|\widehat p|\le1$. Splitting its Fourier series at frequency $K\ge1$ gives $\|p\|_2^2\le C K^2+K^{-2}\|\nabla p\|_2^2$. For large $y=\|p\|_2^2$ choose $K^2=y/(2C)$, so $y'=-2\kappa\|\nabla p\|_2^2\le-c\kappa y^2$. Approximation of point masses gives the bound. At early times use $q(z_t)\le4\sum_j\|\sigma_j\|_\infty^2$. Consequently the $L^2$ norm of the right side of (2) times $\sqrt3$ bounds the error in $\sqrt{S_4}$. The constants can deteriorate as diffusivity vanishes.

## 2. Stopped statistical zero modes under (H)

Fix increasing levels $a_1,\ldots,a_N$. For example use a fixed forcing length $L$ and take successively doubled separations from $r$ up to $L$. A useful size is $b(z)=W_1(z^+,z^-)$ with the periodic distance. Equivalently use its Lipschitz dual. It starts at $r$ for a short dipole. Then $q(z)\le (\sum_j{\rm Lip}(\sigma_j)^2)b(z)^2$. Another choice which involves no transport optimization is $b(z)=\sqrt{q(z)}$ with levels measured in forcing units. Zeros of $q$ need not correspond to a vanishing tracer difference. Choose increasing thresholds above the starting size or record already attained thresholds at time zero.

Let $\tau_i$ be first entrance into $b\ge a_i$ before killing, $\tau_0=0,\ \tau_{N+1}=\infty$. Never reached levels have infinite entrance times. Assume continuous sizes up to killing, or count simultaneous crossings at the same time. For bounded measurable $f$ define the payoff to be zero on nonentrance and otherwise $c_{\tau_i}^4 f(X_{\tau_i})$. Write its unit-mass expectation as
$$
K_i f(X)=\mathbb E_X[{\bf1}_{\tau_i<\infty}\,c_{\tau_i}^4 f(X_{\tau_i})] .
$$
**Stopped zero-mode statement.** Assume (H), the strong Markov property at exit times on the enlarged state of normalized signed distribution and reversed carrier state or history. Start at unit mass and write $Y_i$ for the above payoff. On $\{t<\tau_i,c_t>0\}$, conditional continuation from $X_t$ and multiplication of masses give
$$
\mathbb E[Y_i\mid\mathcal F_t]=c_t^4 K_i f(X_t).
$$
On $\{\tau_i\le t\}$ this conditional mean is the frozen payoff, and after killing without an exit it is zero. In particular it is a martingale with constant expectation. This is the stopped statistical zero mode of unforced transport used here. Its degree four refers to rescaling the initial signed mass. The same argument works for integrable payoffs by truncation. No almost-sure entrance is required.

Write $K_{j\to i}$ for the same expectation on restart at an earlier level. Under (H), conditioning at the earlier entrance and multiplying the two mass factors gives $K_i=K_j K_{j\to i}$ for $0<j<i$. In particular the direct transfer and the two consecutive transfers are identical with the full state and weight. A projection onto a few scalar multipliers need not preserve this identity.

## 3. Direct interval bounds and conditional restart representation

Define the path costs without restarting the process,
$$
 I_i=\int_{\tau_i}^{\tau_{i+1}}c_t^2 q(z_t)\,dt,\qquad
 A_i=\mathbb E[I_i^2],\qquad i=0,\dots,N.
$$
Use zero integrand after killing and zero cost for empty or never-entered intervals. If the next exit fails, the current interval still includes its whole remaining integral. Thus $I=\sum_i I_i$ pathwise. By (1),
$$
3\sum_{i=0}^N A_i\ \le S_4(r)\ \le
3\left(\sum_{i=0}^N\sqrt{A_i}\right)^2\ \le 3(N+1)\sum_{i=0}^N A_i. \tag{3}
$$
The first bound drops nonnegative cross terms, the second uses the triangle inequality in $L^2$ and the last uses Cauchy–Schwarz. No Markov assumption or independence between intervals enters. With $N=0$ all bounds equal $3\mathbb E[I^2]=S_4$. Even for many levels the $A_i$ are components of the same square-moment calculation, with no general saving in their evaluation.

**Restart identity under (H).** Assume the strong Markov property at exit times for the enlarged state of normalized signed distribution and sufficient reversed carrier state or history. For unit mass at the entry to interval $i$, let $\sigma$ be the waiting time to the next threshold, or infinity for the last interval. With $K_0$ the identity, set
$$
g_i(X)=\mathbb E_X\!\left[\left(\int_0^\sigma c_v^2 q(z_v)\,dv\right)^2\right].
$$
Then $A_i=\mathbb E_{\rm init}K_i g_i$, where the outer average is over the initial state. Indeed, on finite entrance the integral $I_i$ is $c_{\tau_i}^2$ times the corresponding unit-mass integral on the continuation. By (H) its conditional second moment is $c_{\tau_i}^4g_i(X_{\tau_i})$. Taking expectations with zero contribution from never-entered intervals proves the identity. The initial term needs no nontrivial harmonic extension.

In nondimensional units write $x=r/L<1$ and use a fixed reference fourth moment $B>0$. For $A=\sum A_i>0$,
$$
0\le
\frac{\log(3 A/B)}{\log x}-\frac{\log(S_4/B)}{\log x}
\le \frac{\log(N+1)}{|\log x|}. \tag{4}
$$
This compares two fixed-reference logarithmic slopes of the same moment calculation. Along an inertial sequence with $x\to0$, $N=O(1+|\log x|)$ and consistent reference normalization, the two slopes from the reference have the same limsup and liminf. The exponent exists for one exactly when it exists for the other. The error in (4) is **not** an error for adjacent-level local slopes. At fixed $\kappa$ a limit below the diffusive cutoff is not an inertial-range measurement. Formula (4) applies also to joint limits, provided one actually stays in the stated cascade overlap. Statistical estimation error is separate.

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

These are additional hypotheses on the joint transport and source experiment. We have not derived them from independent carrier statistics. In particular the terminal lower bound is a visibility condition, not a consequence of geometric exit. Then $S_4(r)\asymp r^\gamma$. Indeed $A_i\le C a_i^{4+2h}w_i$ for $i<N$. In the middle bound of (3) the resulting sum divided by $r^{\gamma/2}$ is geometric with positive exponent $2+h-\gamma/2$. The last term gives the matching lower bound. No assertion is made that the three tests hold for the inverse cascade. At zero diffusivity noncoalescing deterministic tracer pairs can have $c_t=1$ forever. The terminal shortcut can then fail badly.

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
