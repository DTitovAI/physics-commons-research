# A nearly cubic time window for a kicked rotor chain

Denis Titov (Independent researcher) · PC-5592

## Statement for the pair

Use fixed physical units and put $T=2\pi/\omega$. Constants below are independent of the number $L$ of sites. Fix the positive inverse temperature $\beta$ and all static and drive parameters.

**Rotors.** On the periodic chain take
$$
 D=\sum_i p_i^2/(2I),\quad V=-J\sum_i\cos(\theta_i-\theta_{i+1}),\quad H_0=D+V,\qquad I>0.
$$
Start from the Gibbs law of $H_0$. Use free drift for $T$ followed by the impulse $-T\nabla V$ evaluated after drift. For any horizon $\tau$, write $B=(1+\tau)^{1/3}$ and $Z=\omega/B$. If $Z\ge(\log\omega)^{12}$ and $\omega$ is sufficiently large, at every $t=nT\le\tau$,
$$
 0\le \frac{\langle H_0\rangle_t-\langle H_0\rangle_0}{L}
 \le C\left(\omega^{-2}+t\exp[-c Z^{1/6}\log Z]\right). \tag{6}
$$
In particular the change per site is $O(\omega^{-2})$ up to $\tau=(\omega/(\log\omega)^{12})^3-1$. For any fixed $0<\eta<3$ this includes $\tau=\omega^{3-\eta}$ at large enough frequency.

**Bosons.** On fixed-dimensional finite boxes with open or periodic bonds take $D=U\sum_i n_i(n_i-1)/2$, $U>0$, the nearest-neighbor hopping sum $K$ of the question and $H(t)=D-(J+\delta J\cos\omega t)K$. Use the canonical Gibbs state of $H_0=D-JK$ at $N/L\le\rho$, without an on-site cutoff. The companion PC-5159 result, Theorem (13), applies with $J_0=J$, $\Omega=\omega$. With $B=1+\tau$, $Z=\omega/B\ge(\log\omega)^{12}$ it gives
$$
 0\le \frac{\langle H_0\rangle_t-\langle H_0\rangle_0}{L}
 \le C\left((1+\tau)\omega^{-2}+t\exp[-c Z^{1/6}\log Z]\right). \tag{7}
$$
The full quantum argument is supplied by the companion proof linked in the submission. Equation (7) is an application of that result and is claimed there only once.

Thus the models admit a common window $\tau=\omega/(\log\omega)^{12}-1$ with vanishing energy change, and the rotor permits the longer choice in (6). In each case one effective energy of lattice range at most $\lfloor Z^{1/6}\rfloor+1$ works throughout the chosen interval. Locality here refers to finite range at a fixed frequency. The terms are unbounded in the local variables. Neither optimality nor a stretched-exponential **duration** is claimed.

## Proof for rotors

The obstruction to an ordinary bounded-variable expansion is that a rare site might acquire momentum comparable with the frequency. [The corrected moment argument](moments.md) uses the exact finite drift on a bond, then a finite ring for the probability of a first crossing. It yields (5) on the true ensemble with $E=1+\sup_{nT\le\tau}L^{-1}\sum_i\langle1+p_i^2\rangle_{nT}$, still unknown.

Apply [the finite expansion](expansion.md) with $m=\lfloor Z^{1/6}\rfloor$, $H^{[m]}=\sum_{r=0}^m T^r H_r$. In particular
$$
 H_1=\tfrac12\{V,D\}=\frac1{2I}\sum_i p_i\partial_i V .
$$
The effective energy changes in expectation by at most $C T L E\exp[-c Z^{1/6}\log Z]$ in one step. At either endpoint the correction of order two and above has absolute expectation at most $C L E T^2$.

To treat the first correction, let $\mu$ be the initial law, $\nu$ the law at the endpoint, and $h_t=(\langle H_0\rangle_t-\langle H_0\rangle_0)/L$. Drift and kick are volume-preserving bijections. Consequently the relative entropy $D_{\rm KL}(\nu\Vert\mu)=\beta L h_t$ by a change of variables. In particular $h_t\ge0$. Conditional on the initial angles, $H_1$ is centered Gaussian with variance at most $J^2 L/(\beta I)$ since $|\partial_i V|\le 2|J|$. Thus $\langle H_1\rangle_0=0$. Applying nonnegativity of the relative entropy against the two tilted initial laws proportional to $e^{\pm\lambda H_1}\mu$ gives
$$
 \lambda |\langle H_1\rangle_t|/L\le \beta h_t+\lambda^2 J^2/(2\beta I),\qquad \lambda>0.
$$
Optimizing or taking limits gives $|\langle H_1\rangle_t|/L\le C\sqrt{h_t}$. This step uses the initial Gibbs law without an equilibrium assumption at later times.

By telescoping the effective change and using both endpoint estimates,
$$
 h_t\le C T\sqrt{h_t}+C E(T^2+t\exp[-c Z^{1/6}\log Z]).
$$
Absorb the first term with $C T\sqrt{h_t}\le h_t/2+C^2 T^2/2$. Since $|V|\le L|J|$ and the initial second moment is $I/\beta$, $E\le C_0+2I\sup h_t$. The factor multiplying $E$ tends to zero uniformly since $\tau\le\omega^3$ and $Z^{1/6}\ge(\log\omega)^2$. This bounds $E$ independently of $L$ and proves (6).

## A fixed range option

For an explicit pair of inequalities without parameter-dependent prefactors, take $\omega$ sufficiently large at fixed physical parameters. The per-site drift is then at most $\omega^{-3/2}$ on the longer rotor window in (6) and at most $\omega^{-1}$ on the boson window in (7). These powers follow by absorbing the constants into the slack. No numerical onset frequency is claimed.

The range can also be independent of frequency. On $1+\tau\le\omega^{3-\eta}$, $0<\eta<3$, use a fixed integer $m_0\ge 12/\eta$ in the rotor construction. The moments needed for (B) are covered by (5) for large frequency. From (C) at $k=m_0+2$ the per-time remainder divided by $E$ is at most $C_{m_0}\omega^{-1}(B/\omega)^{m_0}$. Integration costs at most $C_{m_0}\omega^{-2}$ and the same argument gives $O_\eta(\omega^{-2})$ drift. For bosons the companion proof gives range $m_0+1$ for $m_0\ge3/\eta$ on $1+\tau\le\omega^{1-\eta}$, $0<\eta<1$, with drift $O_\eta(\omega^{-1-\eta})$. These fixed truncations trade the smaller rate for a fixed spatial range.

## Interpretation

The construction gives a finite-range energy with a very small *rate* over a diverging polynomial window. Growth estimates for high moments set the window, much as the drift identity determines which power of momentum enters the next estimate. Extending the time to $\exp(c\omega^\alpha)$ would require additional control of momentum and occupation tails. That stronger scoped milestone remains open here.
