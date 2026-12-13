# Matching both bounds to first order in anharmonicity

Use the notation and order of limits in [the main proof](proof.md). Set
$$
 s=\beta T,\quad \Delta=\sqrt{m^4+4m^2},\quad
 \rho=(m^2+2-\Delta)/2,\qquad d=2\rho/(1+\rho).
$$
For fixed $m,\gamma>0$ the equilibrium result is
$$
 D_{\rm GK}=\frac{\rho}{4\gamma}
 \left[1+\left(6d-\frac32 d^2\right)s+O(s^2)\right],
 \qquad s\downarrow0 .                                      \tag{11}
$$
The upper and optimized lower endpoints of (8) have the same expansion. This concerns local linear response at a homogeneous temperature. It does not assume the nonlinear macroscopic equation.

## 1. An almost optimal test

Rescale positions and momenta by $\sqrt T$. This replaces $T,\beta$ by $1,s$ in the dynamics and equilibrium. Energy, current and the tests $h$ are multiplied by $T$, so the diffusivity ratios are unchanged. Take $c_j=\rho^j/2$ through distance $R$.

At $s=0$ the unnormalized trial sum is
$$
 -\sum_i p_i\sum_{j=1}^R c_j(U_{i+j}-U_{i-j}),
 \qquad U_i=(m^2+2)q_i-q_{i-1}-q_{i+1}.
$$
The recurrence $(m^2+2)c_j=c_{j+1}+c_{j-1}$ for $j\ge2$, with $(m^2+2)c_1-c_2=1/2$, leaves the symmetric current, up to terms of order $\rho^R$ supported at offsets $R,R+1$. The harmonic total current is killed by the harmonic $A$, since the skew difference of shifts commutes with the symmetric force matrix.

For clarity, in the normalized ring norms, uniformly for $N>2R+4$ and $0\le s\le1$, this yields
$$
 \|J-\mathcal H_{\bf1}\|+\|A\mathcal H_{\bf1}\|
 \le C_m(s+\rho^R).                                          \tag{12}
$$
Indeed each single-offset trial term, its $A$ derivative and the current depend on a bounded number of coordinates within a fixed distance of the sites $i,i+j$. Their changes from their polynomial formulas at zero when evaluated on the **same** configuration are bounded by $s$ times fixed-degree polynomials in absolute coordinates, uniformly in $j$. This follows by differentiating in $s$, since $1+3s r^2\ge1$. The Gibbs moments are uniform by [the static estimates](limits.md) and Hölder's inequality. In sums over $i$, disjoint momentum supports give zero covariance for these terms. Indeed the current and tests have one odd site, and the full derivative of each two-site test has only two-odd terms and the telescoping contribution in (1), identical at both parameter values. For each fixed offset only boundedly many translates can share a momentum site. The truncated harmonic boundary residual has the same norm bound with factor $\rho^R$ by this argument, since its normalized sum is a linear combination of the antisymmetric offset currents. Its harmonic derivative vanishes by the same commuting-matrices argument. Summing in $j$ costs at most the convergent geometric sum. This proves (12) without comparing norms by a full-volume density ratio.

In (5) use the multiple $\mathcal H_{\bf1}/(2\gamma)$ after taking the limits. Optimizing a scalar multiple can only improve that test. Completing the ordinary square and using (12) gives
$$
 0\le\chi(D_+-D_-(c))\le
 \lim_{N\to\infty}\left(\frac{\|J-\mathcal H_{\bf1}\|^2}{2\gamma}
          +\frac{\|A\mathcal H_{\bf1}\|^2}{16\gamma^3}\right)
 \le C_{m,\gamma}(s+\rho^R)^2.
$$
For every fixed $s>0$ choose finite $R$ with $\rho^R\le s$. At zero let $R\to\infty$ after taking the volume and frequency limits. This proves first-order matching without interchanging the anharmonic limit and an infinite time integral.

## 2. Computing the static term

In the scaled equilibrium at unit temperature, let $\mathbb E_s$ denote infinite-volume expectation. Static local polynomial expectations have bounded one-sided derivatives through any fixed order near zero. Indeed the kernels and polynomial insertions in [limits.md](limits.md) have those derivatives in Hilbert–Schmidt norm by Gaussian domination on $s\ge0$. The isolated normalized top projection and eigenvalue inherit them by the contour resolvent formula. One can differentiate finite-ring local expectations and pass to the limit: after separating the top projection each derivative of the complementary power is bounded by a polynomial in the length times an exponentially decreasing factor, using two Hilbert–Schmidt factors for traces.

Position integration by parts gives $\mathbb E_s[m^2 q_0^2+r_0^2+s r_0^4]=1$. Restoring the temperature, the mean energy per site is
$$
 e(T)=T\left(1-\frac s4\mathbb E_s r_0^4\right).
$$
The covariance of the unit harmonic positions is $\rho^{|i-j|}/\Delta$ by solving the tridiagonal inverse. Hence the harmonic variance of a stretch is $2(1-\rho)/\Delta=d$ and
$\chi/T^2=e'(T)=1-\frac32 s d^2+O(s^2)$ at fixed $\beta$.

By momentum independence,
$$
 B/T^2=\tfrac14\mathbb E_s[(r_0+r_{-1}+s(r_0^3+r_{-1}^3))^2].
$$
To first order this equals the harmonic answer with spring stiffness $k=1+3ds$. To verify, the explicit cubic terms inside the square give the same derivative as replacing each $r^3$ by $3d r$ by Gaussian pairing. In the Gibbs derivative of the quadratic term the insertion $r_j^4/4$ has the same covariance with every quadratic as $3d r_j^2/2$. This is again Gaussian pairing, first at finite volume with the corresponding stretch variance, then in the limit. Those are exactly the two stiffness derivatives.

For spring stiffness $k$, $B/T^2=k\rho(k)/2$ by the same tridiagonal inverse, where $\rho(k)+1/\rho(k)=2+m^2/k$ and $0<\rho(k)<1$. Thus $\rho'(1)/\rho=m^2/\Delta=1-d$. It follows that
$$
 \frac{B}{T^2}=\frac{\rho}{2}\left[1+3d(2-d)s+O(s^2)\right].
$$
Dividing by $2\gamma\chi/T^2$ yields (11). The first correction is strictly positive.
