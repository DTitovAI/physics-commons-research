# Delayed phase mixing and a common non-Dirac backward limit for bounded Navier–Stokes velocities

Denis Titov (DTitovAI) · Research draft for PC‑3128 · 12 December 2026 · Developed with OpenAI Codex

## 1. What is proved

Work on the unit three-torus with coordinates $(x,y,z)$ and unit volume. Write $\tau=1/2$ and take any fixed real smooth nonconstant one-periodic function $H$ with mean zero. We construct smooth deterministic incompressible Navier–Stokes solutions with viscosities $\nu_j\downarrow0$, **one common nonzero force** $f=(F(z),0,0)$, $F(z)=\sin(2\pi z)$, and explicitly specified viscosity-dependent smooth initial data. On $0\le r\le1$ the speeds and kinetic energies are bounded independently of $j$.

Fix any terminal time $\tau<T\le1$ and any Schmidt number $c>0$. Run a tracer backwards from $(x,y,z)$ at $T$ with diffusivity $\nu_j/c$. Along a single sequence independent of the endpoint, for **almost every endpoint**, the entire conditional path law converges weakly, in the uniform topology, to the law of
$$
 \left(x-\tfrac12(T^2-r^2)F(z)-(\tau-r)_+ H(\Theta),\ y,\ z\right)
       \pmod 1,\qquad 0\le r\le T,                         \tag{1}
$$
where $\Theta$ is uniform on the unit circle. There is only **one** random variable for all earlier times. The exceptional set can be chosen independent of $T$ and $c$. The randomness is solely that of the tracer. No averaging of the flow, the terminal point or the viscosity is used in (1).

For $H(v)=\sin(2\pi v)$, $T=1$ and $s=1/4$, the random part of the lifted longitudinal position has the arcsine law on $[-1/4,1/4]$ with variance $1/32$. Its interval has length $1/2$, so the torus limit is non-Dirac as well. The two times are strictly positive. For general $H$ the image contains a nontrivial interval and the limit is again non-Dirac for every $s<\tau$.

There is also positive dissipation at an interior time. As measures on $[0,1]$,
$$
 \nu_j\|\nabla u_j(r)\|_2^2\,dr\ \rightharpoonup\
 \tfrac12\|H\|_2^2\,\delta_{\tau}.                         \tag{2}
$$
In particular the dispersion is not a short-time artifact of diverging initial energy.

**Scope.** The construction addresses the conditional-law requirement with specified varying data. The initial longitudinal velocity has fine oscillations of order-one amplitude and does not converge strongly in $L^2$. The flow is a special triangular solution, with no feedback into its transverse shear. It is neither evidence of a universal turbulent law nor a solution with a common smooth initial datum as required in the registered Lean milestone. We do not identify the limiting path as a trajectory of the weak limiting velocity. That stronger statement would be false here.

## 2. Data and exact evolution

For integer $j$ sufficiently large put
$$
 L=j^{32},\quad N=\lceil e^L\rceil,\quad
 \nu=\frac1{N^2L},\quad \epsilon=e^{-L/4},\quad
 M=j^4,\quad w=j^{-8},\quad D=j^{-2}.
$$
Write $\theta=Nz\bmod 1$, $d(\theta)=\operatorname{dist}(\theta,\mathbb Z)$.
Let $G$ be a nonnegative smooth bump supported in $(-1,1)$ of positive integral, bounded by one. Use its narrow periodic version
$$
 G_L(\theta)=\sum_{q\in\mathbb Z}G(L(\theta-q)),\qquad
 B(r,\theta)=P_{r/L}G_L(\theta),\qquad P_a=\exp(a\partial_\theta^2).
$$
Divide the circle into $M$ equal cells. In each cell $m$ with midpoint $\theta_m$, choose $0\le\chi_m\le1$ smooth, supported in its interior and equal to 1 at distance at least $w$ from its boundary. Use translated copies with $|\chi_m'|\le C/w$. With $d_m=d(\theta_m)$ choose integer longitudinal-pattern frequencies
$$
 k_m=\left\lceil\exp\left(L/4+L d_m^2/(4\tau)\right)\right\rceil .
                                                               \tag{3}
$$
In particular $k_m\le2e^{3L/8}$ and $k_m\sqrt\nu\to0$ uniformly. The initial data are
$$
 u_j(0)=(a(y,z),\,\epsilon G_L(Nz),\,0),\qquad
 a(y,z)=\sum_m\chi_m(Nz)H(k_m y).
$$
The centers and cutoffs are deterministic. If desired the transverse spatial mean can be removed by a Galilean translation in $y$ with speed $\epsilon\int G_L$. The forcing does not change. We keep the simpler formula above.

The exact solution is
$$
 u_j(r)=(U(r,y,z)+Q(r,z),\, b(r,z),\,0),\qquad
 b=\epsilon B(r,Nz),\quad
 Q=\frac{1-e^{-4\pi^2\nu r}}{4\pi^2\nu}F(z),
$$
$$
 \partial_r U+b\partial_y U=\nu(\partial_y^2+\partial_z^2)U,
 \qquad U(0)=a.                                               \tag{4}
$$
Indeed the transverse shear solves the heat equation, the transport of $Q$ vanishes and pressure can be constant. The solution is global and smooth by the linear parabolic equation at each $\nu>0$. The maximum principle gives $|U|\le\|H\|_\infty$ and $|b|\le\epsilon$. Also $Q=rF+O(\nu)$ uniformly. The choice of $\nu$ is what makes the heat time in $\theta$ equal to $r/L$.

Call $z$ good at stage $j$ if $\theta$ is at distance at least $4w$ from every cell boundary and $d(\theta)\in[2D,1/2-2D]$. The complement has volume at most $8Mw+8D$, summable in $j$. Thus almost every $z$ is eventually good along this common sequence. Throughout the proof we can perturb a good $\theta$ by up to $2w$ without leaving its plateau or switching to the opposite nearest integer. At every such point $\theta'$,
$$
 d'=d(\theta')\ge D,\qquad d'\le1/2-D,\qquad
 |d'-d_m|\le 2/M,\qquad d'/d_m\to1
$$
uniformly. In what follows all uniform estimates on good points also allow starting within $w$ of a good $\theta$.

## 3. Two estimates for the heat tail

Fix $0<\eta<\min(\tau,1-\tau)$. Then for some $a_\eta>0$ and all sufficiently large $j$,
$$
 \sup_{0\le r\le\tau-\eta}\ k_m\epsilon |B(r,\theta')|
 \le e^{-a_\eta L D^2}.                                       \tag{5}
$$
On each closed interval $J\subset(\tau,1]$ of positive length there is $a_J>0$ such that
$$
 k_m\epsilon |\partial_\theta B(r,\theta')|\ge e^{a_J L D^2},
 \qquad \partial_\theta^2 B(r,\theta')>0,\qquad r\in J.          \tag{6}
$$
The first derivative has a fixed sign in this neighborhood, toward the nearest bump.

Here are details controlling the very small tails. The periodic heat integral is the sum over all source copies of
$$
 \sqrt{\frac L{4\pi r}}\int_{-1/L}^{1/L}
 e^{-L(\theta'-q-v)^2/(4r)}G(Lv)\,dv .
$$
For (5) the distance to all sources is at least $d'-1/L$. The nearest term is bounded by $C(Lr)^{-1/2}\exp[-L(d'-1/L)^2/(4r)]$. The sum has the same bound up to a fixed factor by Gaussian decay of more distant copies. Since $L D^2\to\infty$ even the prefactor $r^{-1/2}$ times this exponential is increasing through $\tau-\eta$. At zero the value is zero. Multiply by $k_m\epsilon\le 2\exp[Ld_m^2/(4\tau)]$. Uniform relative closeness of $d'-1/L$ and $d_m$ proves (5).

On $J$ the derivative of the nearest term has constant sign and magnitude at least
$$
 c_J\sqrt L\,d'\,\exp[-L(d'+1/L)^2/(4r)].
$$
This uses its mass $\int G/L$ and derivative factor $L|\theta'-q-v|/(2r)$. The next copy is at distance at least $1-d'-1/L$. The difference of its squared distance and $(d'+1/L)^2$ is at least $D$ for large $j$. Thus all other derivative terms combined are smaller by a factor bounded by a polynomial in $L$ times $e^{-LD/4}$, using $r\le1$. Multiplication by the lower bound in (3) proves (6). Finally every Gaussian in the sum has positive second derivative there because $(d'-1/L)^2>2r/L$. The margin in each exponential is of order at least $LD^2=j^{28}$.

## 4. Conditional mixing by a single Brownian coordinate

Start a backward tracer in the $(y,z)$ plane at time $R\le1$ from a point $(y_0,z_0)$ within $w$ in $\theta$ of a good point. In a continuous lift its coordinates for $q\le R$ are
$$
 Z_q=z_0+\sqrt{2\nu/c}\,W^z_{R-q},\qquad
 Y_q=y_0+\sqrt{2\nu/c}\,W^y_{R-q}-\epsilon\int_q^R B(v,NZ_v)\,dv .
                                                               \tag{7}
$$
For fixed $\eta>0$, $R\in[\tau+\eta,1]$ and $q\le\tau$, the law of $k_mY_q\bmod1$ approaches uniform. Convergence of each fixed nonzero Fourier coefficient to zero is uniform over these starts and times. This step concerns individual terminal points, including fixed $y_0$.

To prove this choose a closed interval $J$ inside $(\tau,\tau+\eta)$, and a nonnegative nonzero smooth $h$ supported inside $J$ with $\int |h'|^2=1$. Decompose $W^z_{R-v}=\xi h(v)+\mathcal W_v$. Indeed the stochastic integral of the derivative of $u\mapsto h(R-u)$ against $W^z_u$ on $[0,R]$ is a standard Gaussian $\xi$ with covariance $h(v)$ with $W^z_{R-v}$. The Gaussian remainder is independent of $\xi$, with uniformly bounded expected supremum. Restrict to $\sup|\mathcal W|\le L^{1/8}$, $|\xi|\le L^{1/8}$. The total omitted probability tends to zero uniformly. Conditioning on the remainder and on $W^y$, let the scalar variable $\xi$ vary in this interval. The entire shift in $\theta$ is $O_c(L^{-3/8})=o(w)$, since $N\sqrt{\nu}=L^{-1/2}$.

For Fourier index $p\ne0$ the part of the phase depending on $\xi$ is
$$
 \Phi(\xi)=-2\pi p k_m\epsilon
 \int_J B\left(v,Nz_0+\sqrt{2/(cL)}(\xi h(v)+\mathcal W_v)\right)\,dv .
$$
Equation (6) and $h\ge0$ give $|\Phi'|\ge C_{p,c,J} L^{-1/2}\exp(a_JLD^2)$. Also $\Phi'$ is monotone because $B''>0$ throughout the interval. Integration of $e^{i\Phi}$ against the standard Gaussian density on the truncated interval is bounded by a fixed constant divided by this lower bound. This follows by integration by parts using the bounded variation of $1/\Phi'$ and the Gaussian density. No cancellation in the remainder or averaging of starting phases is required. This proves the asserted convergence by Fourier approximation on the circle.

## 5. The velocity switches off in the interior of the time interval

The representation of $U(R,y_0,z_0)$ is the expectation of $a(Y_0,Z_0)$ in (7) **with $c=1$**, the diffusivity in (4). It follows by backward Itô calculus. With probability tending to one uniformly, $NZ_v$ stays on the same plateau for all $v$, by the Brownian supremum bound. Hence the integrand can be replaced in expectation by $H(k_mY_0)$ with an $o(1)$ error.

For $R\le\tau-\eta$ equation (5) bounds the change of the phase due to drift by $o(1)$ while $k_m\sqrt\nu\to0$ controls the noise. For $R\ge\tau+\eta$ the mixing estimate of §4 and the zero average of $H$ apply. Thus uniformly for starts as above,
$$
 \begin{array}{ll}
 U(R,y_0,z_0)=H(k_m y_0)+o(1),&0\le R\le\tau-\eta,\\
 U(R,y_0,z_0)=o(1),&\tau+\eta\le R\le1 .
 \end{array}                                                   \tag{8}
$$
The Brownian representation is a way to evaluate a deterministic velocity. Its expectation has already been taken in (8).

## 6. Proof of the path law

Now use the actual tracer at Schmidt number $c$ from the fixed terminal point at $T>\tau$. Its transverse lift (7) converges uniformly in probability to $(y,z)$ since $|b|\le\epsilon$. For eventually good $z$ its entire phase coordinate $NZ_r$ stays within $w$ of the starting phase with probability tending to one. Put $\Theta_j=k_m Y_0\bmod1$. By §4, $\Theta_j$ tends in law to uniform. Moreover
$$
 \sup_{0\le r\le\tau-\eta}
 \operatorname{dist}_{\mathbb T}(k_mY_r,\Theta_j)\longrightarrow0
 \quad\text{in probability}
$$
by subtracting (7) at zero, using (5) and $k_m\sqrt\nu\to0$. This is why the same phase persists over the early interval.

The longitudinal coordinate equals $x-\int_r^T(U(q,Y_q,Z_q)+Q(q,Z_q))\,dq$ plus independent Brownian noise of amplitude $\sqrt{2\nu/c}$. The force integral tends to $(T^2-r^2)F(z)/2$ uniformly in $r$ in probability. Apply (8) on the two outer intervals. The transition window contributes an error at most $4\eta\|H\|_\infty$ to replacement of the $U$ integral by $(\tau-r)_+H(\Theta_j)$. First let $j$ tend to infinity at fixed $0<\eta<T-\tau$, then let $\eta\downarrow0$. This proves a uniform-in-time approximation in probability. The continuous mapping theorem proves (1).

## 7. Dissipation and checks on interpretation

The $y$ average of $U$ is identically zero by (4). Thus it has zero cross term with $Q$ in energy and dissipation. On every good cell the integral in $y$ of $|H(k_m y)|^2$ equals $\|H\|_2^2$. Equation (8), the shrinking bad set and the uniform speed bound give $\|U(r)\|_2^2\to\|H\|_2^2$ for $r<\tau$ and zero for $r>\tau$. Its energy identity is
$$
 \frac12\|U(t)\|_2^2+\int_0^t\nu\|\nabla U(r)\|_2^2\,dr
 =\frac12\|a\|_2^2 .
$$
The transverse dissipation is bounded by $\epsilon^2/2$, and the forced part is $O(\nu)$. Testing distribution functions on either side of $\tau$ gives (2). Also $\nu\|\nabla u_j(0)\|_2^2\to0$ by $k_m^2\nu\to0$, $(Lw^2)^{-1}\to0$ and $\epsilon^2 L\to0$.

The oscillatory data have weak limit zero by testing first against finite Fourier polynomials in $y$. Their nonzero limiting norm rules out strong convergence. The small transverse velocity changes by much more than $\sqrt{\nu}$ across a distance of that order near its narrow peak, so [the transverse rigidity hypothesis](transverse.md) fails. The result is compatible with ordinary vanishing-noise uniqueness for a fixed smooth shear. The weak velocity limit here is $(rF(z),0,0)$ away from the transition time. Losing the microscopic velocity label is essential.

A further observable uses a fixed smooth tracer scalar with initial value $\cos(2\pi x)$ at $s<\tau$. Its value at $T>\tau$ converges, by (1), to
$$
 \operatorname{Re}\left(e^{2\pi i(x-(T^2-s^2)F(z)/2)}
        \int_0^1 e^{-2\pi i(\tau-s)H(v)}\,dv\right).
$$
The modulus of the integral is strictly less than one by continuity and nonconstancy. Bounded convergence and the scalar energy identity therefore give a strictly positive limiting scalar dissipation, equal to one quarter of one minus the squared modulus. This check does not use varying initial scalar data. The velocity data still vary.

See [the scope and references](context.md) and [quantitative checks](delay_check.py). All limiting statements above are arguments on paper.
