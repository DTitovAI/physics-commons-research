# Examples, an obstruction to a shortcut and a two-time estimate

This note uses [the conventions of the proof](proof.md). Coordinates on the torus have period $2\pi$ and averages have mass one.

## An exact Euler trajectory outside the vanishing-tail regime

Let
$$
 F(y)=\sum_{j\ge1}2^{-j/3}\sin(2^j y),\qquad
 C(y)=2+\frac1{10}\sum_{j\ge1}2^{-j/3}\cos(2^j y).
$$
Both are $C^{1/3}$. Split the increment series where $2^j|h|$ reaches one and use $\min(2,2^j|h|)$ on each factor. Also $C>1$. Put
$$
 u(t,x,y,z)=\big(F(y)+\sin(z-t C(y)),\ 0,\ C(y)\big).
$$
This is divergence free. The only advective differentiation of the first component is $C(y)\partial_z$, canceling $\partial_t$. The other equations hold with constant pressure, as can also be checked directly in divergence form. The time derivative of the sine term is uniformly bounded in $C^{1/3}$ on compact time intervals, giving the required strong continuity. The fixed positive third component and nonconstant first component on every time interval ensure turning at every point. The energy is constant directly by translation in $z$.

For $h_j=\pi 2^{-j}$ the Fourier coefficient of the third-component increment at frequency $2^j$ in $y$ has magnitude $2^{-j/3}/10$. Thus $|h_j|^{-1/3}\|\delta_{h_j}u\|_{L^3}$ is at least $1/(10\pi^{1/3})$. This violates the usual vanishing critical increment condition. Removing the sine term in $z$ instead gives a stationary rough example with directions in a fixed great circle. It passes the transverse-component test.

Another elementary distinction concerns time. For the translating shear $v(t,x,y,z)=(F(y-t),1,0)$ the spatial norm is bounded uniformly. It solves Euler, but the $y$-Fourier coefficient at $2^j$ of $v(h_j)-v(0)$ has magnitude $2^{-j/3}$. Taking another spatial increment $h_j$ shows that the critical spatial seminorm of this time difference stays bounded below. The solution does not satisfy the time hypothesis of the card. Freezing physical time in the tangent proof would fail there.

## One invariant direction alone cannot kill an algebraic flux

Take the periodic, smooth, divergence-free profile
$$
 W=(\cos y+\sin(y+z),\ \cos z,\ \sin y) .
$$
It is invariant in the first coordinate and its transverse values span two directions. One can subtract $W(0)$ to anchor it without changing the stress or gradient. Test at unit scale with an even product kernel whose last two factors have first cosine moment $c\in(0,1)$. The averaged stress flux is
$$
 \int -\operatorname{Cov}_\rho(W):\nabla\bar W
 =\int\bar W\cdot\overline{W\cdot\nabla W}
 =\frac{c^2-c^4}{4}>0 .                                               \tag{8}
$$
Here the covariance is taken at each center. The first equality is integration by parts using divergence freedom. For the second, the two modes of $W_1$ have filter multipliers $c,c^2$ respectively. Their pairings with $W\cdot\nabla W_1$ before filtering are $1/4,-1/4$. The transverse modes contribute zero. The sign reverses on negating $W$.

This is a finite-scale obstruction to using (5) alone in the proof. The profile is not asserted to be an Euler tangent. It is smooth and gives no dissipative counterexample. The test in [modes.py](modes.py) evaluates the finite Fourier convolution exactly for rational moments. Smooth even compactly supported one-dimensional probability kernels attaining any such moment exist by mixing bumps with cosine integrals on either side of the target.

## A finite joint-moment inequality

Assume $|u|\le V$ with $V>0$. Integrate (1) on the turning set and (3)–(4) on its complement. For each integer $n\ge1$ and each fixed pair of times,
$$
 \begin{aligned}
 |E'(t)|&\le\|D(t)\|_1\\
 &\le C M^2\eta(t,s)+C M^3
 \int\left(1-\frac{|u(t,x)\times u(s,x)|^2}{V^4}\right)^n dx .          \tag{9}
 \end{aligned}
$$
Indeed the integrand is between zero and one and equals one on the entire collinearity set. It is a finite polynomial in the two velocities, of degree at most $4n$ in the combined variables. As $n\to\infty$ the integral decreases to the volume of the collinearity set including zeros. The convergence need not be uniform in the time lag. For example, a fixed finite order may approach one as $s\to t$ even when the limiting collinearity volume is zero for every nearby distinct time.

This is a conditional estimate on unforced critical Euler solutions with a time modulus. It gives a quantity that can be tested in an ensemble with deterministic caps. The two-time moments and the strong time modulus are extra information. They are not supplied by the equal-time spectrum in [PC-714](https://openrsi.foundation/openrsi-physics/#commons/p/PC-714), and no closure or inviscid-limit assertion follows.
