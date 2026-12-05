# An entropy bound at a finite quantum current threshold

Consider a time-independent finite-dimensional Lindblad generator $\mathcal L$ with a unique stationary density $\pi$, initially in $\pi$. Assume a finite set of bounded thermally paired channels, $L_k=e^{s_k/2}L_{\bar k}^\dagger$, and real increments $w_{\bar k}=-w_k$. Zero-weight channels are allowed. A full jump record is used in the proof; the resulting bound is on the marginal observable $T=\inf\{t:J_t\ge a\}$, $a>0$. All operators below are restricted to the support of $\pi$. Assume positive stationary drift $j$. The proof allows negative jumps, overshoot, coherent conditional states and real incommensurate weights.

Write $A_k=L_k^\dagger L_k$, $a_k=\operatorname{tr}(\pi A_k)$, $W=\sum_k w_k A_k$ and $S=\sum_k s_k A_k$. For an operator $B$ write $\bar B=\operatorname{tr}(\pi B)$ and let $P(B)$ be the centered solution of
$$
\mathcal L^\dagger P(B)=B-\bar B I,\qquad \operatorname{tr}(\pi P(B))=0.
$$
Thus $j=\bar W$ and $\sigma=\bar S$. The operator width is $\operatorname{osc}B=\lambda_{\max}(B)-\lambda_{\min}(B)$. All systems of linear equations below have dimension at most the square of the Hilbert dimension.

Remove inactive channel pairs, and define
$$
c_k=\frac{a_k-a_{\bar k}}{a_k+a_{\bar k}},\quad
D=\sum_k c_k^2 A_k,\quad W_1=\sum_k w_k c_k A_k,
\quad \mathcal V=\sum_k c_k\,\mathcal D[L_k],
$$
where $\mathcal D[L]\rho=L\rho L^\dagger-\{L^\dagger L,\rho\}/2$. Put
$$
U=P(W),\quad j_1=\overline{W_1-\mathcal V^\dagger U},\quad
U_1=P(W_1-\mathcal V^\dagger U),\quad Z=P(2D-S),\quad K=-\log\pi .
$$
The rate family $L_k(\theta)=\sqrt{1+\theta c_k}\,L_k$ leaves $H$ fixed. It is used only to compute a response. $j_1$ is the derivative of the stationary drift and $U_1$ is the derivative of the Poisson solution with its constant pinned using the original $\pi$. In particular $\bar W_1=j$ by antisymmetry within each pair. $\mathcal V^\dagger U$ gives the deviation from the classical edge-resolved response.

Let $\rho_*$ denote the mean state just after first passage. Set $\Delta B=\operatorname{tr}[B(\rho_*-\pi)]$. We use the following mean stopped entropy in units of $k_B$:
$$
\Sigma_*=\mathbb E\!\sum_{t_i\le T}s_{k_i}+\Delta K .
$$
This adds the change of stationary-reference system surprisal to bath entropy. It can be measured in the eigenbasis of $\pi$ at the two endpoints. A nonselective initial measurement leaves the stationary input intact. We do not assume the conditional state at a random hitting time is stationary.

## A bound computable without solving the first-passage distribution

Let $b$ bound the range of the overshoot $O=J_T-a$. The largest positive increment always works; for a skip-free integer current at an integer threshold one can use $b=0$. Define
$$
B=\tfrac12[\Sigma_*+\operatorname{osc}(Z-K)],\qquad
h=\max\{a-\operatorname{osc}U,\;aj/\lambda_{\max}(W)\}.
$$
Both are positive. With $[x]_+=\max(x,0)$, the finite-threshold inequality is
$$
\boxed{\displaystyle
\frac{\operatorname{Var}T}{(\mathbb ET)^2}\ \ge\
\frac{1}{B}\left[
\frac{|j_1|}{j}-
\frac{\operatorname{osc}U_1+(b+\operatorname{osc}U)\sqrt B/2}{h}
\right]_+^2 .}
\tag{1}
$$
The right-hand side uses the stopped mean entropy, threshold, jump weights and finite-dimensional stationary data. It needs neither a first-passage variance nor a derivative of an unknown hitting-time distribution. The conservative positive part can vanish, particularly at small thresholds. Endpoint measurements allow the stronger forms below.

### 1. Optional stopping and the entropy budget

For a bounded Hermitian observable $F$, conditional Lindblad evolution gives $\Delta F=\mathbb E\int_0^T\operatorname{tr}(\mathcal L^\dagger F\,\rho_t^c)\,dt$, where $\rho_t^c$ is the state conditioned on the record up to $t$. The compensated jump counts likewise give $\mathbb EJ_T=\mathbb E\int_0^T\operatorname{tr}(W\rho_t^c)\,dt$ and the corresponding identity for $S$. In particular
$$
j\mathbb ET=a+\mathbb E O-\Delta U,\qquad
j\mathbb ET\ge h .
$$
The second entry of $h$ follows from $a\le\mathbb E J_T\le\lambda_{\max}(W)\mathbb ET$.

Define $F_*=\mathbb E\int_0^T\operatorname{tr}(D\rho_t^c)\,dt$. At stationarity $2\bar D\le\sigma$. To prove this, in the eigenbasis of $\pi$ resolve channel $k$ into fluxes $x_{ij}=|\langle i|L_k|j\rangle|^2\pi_j$ and their reverses $y_{ij}=|\langle j|L_{\bar k}|i\rangle|^2\pi_i$. Then $\log(x_{ij}/y_{ij})=s_k+\log\pi_j-\log\pi_i$ whenever the flux is nonzero. The system-log terms cancel after summation by stationarity, since the commutator contributes zero to the diagonal of $\mathcal L\pi$ in this basis. The log-sum inequality and $(x-y)\log(x/y)\ge2(x-y)^2/(x+y)$ give the stated rate inequality, counting each forward/reverse pair once. Poisson compensation now gives the exact identity
$$
2F_*=\Sigma_*+\Delta(Z-K)-(\sigma-2\bar D)\mathbb ET .
\tag{2}
$$
Consequently $F_*\le B_*=(\Sigma_*+\Delta(Z-K))/2\le B$. Positive drift requires at least one active pair with $c_k\ne0$. Starting from $\pi$, the initial live occupation has strictly positive mean $D$, so $F_*>0$.

### 2. Information available before the current hits the threshold

The Fisher information of the stopped record **including any fixed terminal state measurement** is at most $F_*$. Here is a direct derivation. Purify the fixed initial state and the jump instrument up to $T\wedge t$, with stopped histories carried unchanged after absorption. Consider the overlap of the two purifications at parameters $-\epsilon/2$ and $+\epsilon/2$. Orthogonal record histories pair the same jump labels and times on each side. In the cross evolution of a live history the no-jump term contains the two anticommutator sides with rates $1\pm\epsilon c_k/2$. In the sum of live and absorbed traces these contribute $-\operatorname{tr}(A_k X)$ and the jump term contributes $\sqrt{1-\epsilon^2 c_k^2/4}\operatorname{tr}(A_k X)$. $X$ is the unnormalized cross density of the history. The fixed Hamiltonian has zero trace contribution. Summing over histories and integrating gives
$$
\langle\Psi_{-\epsilon/2}|\Psi_{+\epsilon/2}\rangle
=1-\tfrac{\epsilon^2}{8}\mathbb E\int_0^{T\wedge t}\operatorname{tr}(D\rho_u^c)\,du+o(\epsilon^2).
$$
There is no term linear in $\epsilon$. The pure-state information is the coefficient of $\epsilon^2/8$ in the loss of overlap modulus. Coarse-graining or measurement cannot raise it. Equivalently Cauchy–Schwarz applied to each measurement amplitude gives the same classical Fisher upper bound. This derivation keeps the stop rule fixed when differentiating and does not time-rescale a coherent Hamiltonian. Passing to the unbounded stopping time is justified below.

### 3. Eliminate the derivative of the hitting law

Use the auxiliary rates above, with the original stationary state held fixed as the initial condition even when $\theta\ne0$. Center $U_\theta$ by $\operatorname{tr}(\pi U_\theta)=0$ and solve $\mathcal L_\theta^\dagger U_\theta=W_\theta-j_\theta I$ with $j_\theta$ its *perturbed stationary* drift. Differentiation at zero gives exactly $j_1,U_1$ above. The compensated current identity reads
$$j_\theta\mathbb E_\theta T=a+\mathbb E_\theta O-\Delta_\theta U_\theta.$$

Measure the unperturbed observable $U$ at the terminal time, with result $u$. For the fixed random variable $Y=jT-O+u$, the derivative of its mean at zero is $-j_1\mathbb ET-\Delta U_1$. Applying the information bound in section 2 to $Y$ yields
$$|j_1\mathbb ET+\Delta U_1|\le\sqrt{F_*}\left(j\,\operatorname{sd}T+\tfrac12[b+\operatorname{osc}U]\right).$$
We used the standard-deviation triangle inequality and the range bound for $u-O$. Replacing $|\Delta U_1|$ by $\operatorname{osc}U_1$, then using (2) and $j\mathbb ET\ge h$, proves (1). If the terminal law and overshoot are known, one can retain their actual values or differentiate the compensated current identity before applying the information inequality to $T$ alone. In particular, for zero overshoot and a fixed reset state at every positive crossing, independent of $\theta$,
$$
\frac{\operatorname{Var}T}{(\mathbb ET)^2}\ge
 \frac{[j_1/j+\Delta U_1/(j\mathbb ET)]^2}{B_*}.
\tag{3}
$$
Replacing $B_*$ by $F_*$ gives a stronger information-cost version as well.

### 4. Regularity and the steady-state classical limit

If $\pi$ is singular, its support is invariant under each jump and the no-jump evolution by positivity of the stationary instrument. Thermal pairing makes this support reducing for the jumps, hence for their $A_k$ and for $H$. On that support $\pi$ is faithful. Uniqueness implies that zero is a simple eigenvalue: a second traceless Hermitian fixed matrix would perturb $\pi$ into another fixed density, and boundedness of the semigroup excludes a Jordan block at zero. These facts ensure the Poisson inverses and the local stationary derivative used above.

For completeness, positive drift controls the stopping tails uniformly in a small auxiliary-rate neighborhood. For real $\xi$ near zero the tilted adjoint, with every counted gain term multiplied by $e^{\xi w_k}$, has a real analytic eigenpair near $(0,I)$ with strictly positive eigenobservable. Its eigenvalue has slope $j_\theta>0$ at zero. Fix sufficiently small $\xi<0$. Positivity of the tilted semigroup and upper/lower eigenvalue bounds of its positive eigenobservable imply $\mathbb E_\theta e^{\xi J_t}\le C e^{-\delta t}$ with locally uniform $C,\delta>0$. Since $T>t$ implies $J_t<a$, $\Pr_\theta(T>t)\le C e^{-\xi a-\delta t}$. This works without a lattice assumption on $w$. Optional stopping follows by truncation. For differentiation, split the tail into $m<T\le m+1$. Fixed-time differentiability follows from the bounded jump expansion. The stopped information estimate at $m+1$ is uniformly bounded by a constant times $\mathbb E_\theta T$ (at nearby $\theta$ the rate multipliers are $c_k/(1+\theta c_k)$). Cauchy–Schwarz thus bounds each derivative of the tail contribution of $T$, a bounded record variable, or any fixed bounded endpoint measurement by $C_a(1+m)e^{-\delta m/2}$. The derivative series converges uniformly. This also permits the response argument for unbounded $T$.

At large $a$, bounded overshoot and Poisson compensation give $\mathbb ET=a/j+O(1)$, $\Sigma_*=\sigma a/j+O(1)$. For a classical chain resolved into individual directed edges and reverses, the perturbation scales each stationary **net** edge flux by $1+\theta$ at the unchanged stationary distribution. Stationary continuity therefore gives $j_1=j$. Equation (1) recovers $\liminf_{a\to\infty}\Sigma_*\,\operatorname{Var}T/(\mathbb ET)^2\ge 2$, the classical first-passage TUR. For a quantum process with $j_1\ne0$, (1) is strictly positive at all sufficiently large finite thresholds and the analogous liminf is at least $2(j_1/j)^2$. An arbitrary quantum generator need not have unit normalized response.

## Relation to earlier work

Hasegawa treats stopping at fixed jump count. Vu and Saito treat finite quantum first passage with a kinetic cost and derive entropy bounds for fixed-time antisymmetric currents. Vu develops fixed-time thermokinetic and kinetic-response inequalities. Menczel et al. relate current and first-passage propagators for integer increments, including the resonantly driven qubit. The rate-asymmetry perturbation, quantum Cramér–Rao method, stationary flux inequality and the large-threshold classical limit all have predecessors. Our claim concerns the **stopped entropy estimate with explicit finite-dimensional overshoot and endpoint corrections**, especially (1), (2), and the reset specialization (3). We found no equivalent finite-threshold formula in these works. [Hasegawa](https://arxiv.org/abs/2106.09870) · [Vu and Saito](https://arxiv.org/abs/2111.04599) · [Vu](https://arxiv.org/abs/2411.19546) · [Menczel et al.](https://arxiv.org/abs/2508.18614) · [Gingrich and Horowitz](https://arxiv.org/abs/1706.09027) · [Worked example](qubit.md)
