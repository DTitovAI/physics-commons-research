# All homogeneous product preparations at zero transverse field

Use [the main notation](proof.md). For $h=0$, take any single-site density matrix $r$, with $a=\operatorname{Tr}rX$. Write it in the $X$ basis. On the window $S=\{1,\ldots,k\}$ use sign strings $s,t$. Put
$$
 B_s=-J\sum_{i<j\in S}W_{ij}s_i s_j,\qquad
 D_j=J\sum_{i\in S}(s_i-t_i)W_{ij}.
$$
The internal sum is over pairs in $S$. Trace out all external sites in the $X$ basis. Their common bra and ket signs $\xi_j$ are independent with mean $a$. The time-dependent entry at time $u$ is exactly
$$
 (r^{\otimes k})_{st}\,\mathbb E\exp\left[-iu\left(B_s-B_t-\sum_{j\notin S}D_j\xi_j\right)\right].
$$
At finite $L$ its Cesàro mean equals the initial entry times the probability that the parenthesized frequency is exactly zero. In particular the diagonal stays fixed. The Cesàro mean of the squared absolute entry equals the squared initial modulus times the collision probability of two independent frequencies. Both assertions follow by averaging finite sums of exponentials. No independence of the *different* frequencies is required.

For $s\ne t$, choose outside sites $k<j<L/2$. Apart from a nonzero common factor the coefficient is
$$
 j^{-\alpha}\sum_{i\in S}(s_i-t_i)(1-i/j)^{-\alpha}.
$$
The sum is an analytic function of $1/j$ near zero. The first $k$ Taylor coefficients cannot all vanish since they are the first $k$ signed power sums times nonzero factors for $\alpha>0$, and the sites have an invertible Vandermonde matrix. In particular at least a fixed positive fraction of all $D_j$ are nonzero for large $L$.

For $|a|<1$, generate each sign by using a fair coin with probability $1-|a|$, otherwise using the sign of $a$. By the variance bound on a binomial variable, except with probability $O_a(1/L)$ at least a fixed positive fraction of all sites now have nonzero coefficients and fair coins. Condition on the selected subset and all other signs. Absorb coefficient signs into the coins. For $m$ remaining positive coefficients, subsets giving the same sum form an antichain. A uniform random maximal chain hits at most one member. Summing inclusion probabilities proves the usual bound $\binom{m}{\lfloor m/2\rfloor}2^{-m}=O(m^{-1/2})$ for any atom. This also bounds the collision probability. When $|a|=1$ the initial state is already diagonal.

For each fixed $k$ the time-averaged reduced state therefore differs from $r((a,0,0))^{\otimes k}$ by $O_{k,\alpha,a}(L^{-1/2})$ in trace norm. Even the infinite-time mean of the **squared** trace norm of the instantaneous difference is $O_{k,\alpha,a}(L^{-1/2})$, by the Hilbert-Schmidt bound in dimension $2^k$. The proof includes all exact degeneracies. The constant need not remain bounded as $\alpha\downarrow0$.

The energy per spin is $-Ja^2/2$. At $a\ne0$ the Gibbs limit follows from Sections 2–4 of the main proof, using the product diagonal in $X$ as the entropy competitor and parity invariance. At $a=0$ the matching Gibbs state is maximally mixed already at finite length. Hence only $a=0$ gives agreement for every local observable, although the $XX$ correlation alone agrees throughout.

## Comparing the prethermal evolution

Set $w_*=\max_j W_{1j}$ and $\nu_L=(\sum_j W_{1j}^2)^{1/2}$. Both go to zero, since $\nu_L^2\le w_*$ and the row normalization diverges. In the frequency formula, the internal difference and the change from omitting internal sites in the mean are $O(Jk^2w_*)$. The standard deviation of the outside field term is at most $2Jk\nu_L$. Using the Lipschitz bound for the exponential, the local state agrees up to $O_k(J|u|(\nu_L+w_*))$ in trace norm with
$$
              (e^{iuJaX}r e^{-iuJaX})^{\otimes k}.
$$
This gives a diverging coherent window. For $a=0$ it retains the initial state, which differs from the diagonal limit unless $r=I/2$. For $a\ne0$ the mean-field time average preserves all entries of equal total $X$ on the window. For example the $+-, -+$ coherence of size $|r_{+-}|^2$ on two sites survives this order of limits, while its true diagonal limit is zero. This is a distinction even for a parity-even test obtained by adding its adjoint.


## Sharp time windows for local dephasing

Here $k$ and $r$ stay fixed and $T=T_L>0$ can grow arbitrarily rapidly. Assume $r_{+-}\ne0$, hence $|a|<1$. Denote the row denominator by $N_L$ and put $H_L=\sum_{j\ne1}d(1,j)^{-2\alpha}$. In particular $\nu_L=\sqrt{H_L}/N_L$. For the instantaneous reduced state $\rho_S(u)$ the following equivalence holds:
$$
 \frac1T\int_0^T\|\rho_S(u)-r((a,0,0))^{\otimes k}\|_1^2\,du\ \longrightarrow\ 0
 \quad\Longleftrightarrow\quad
 \frac{JT}{N_L}
 \begin{cases}\sqrt{H_L}&k=1,\\1&k\ge2\end{cases}
 \ \longrightarrow\ \infty . \tag{8}
$$
Thus the one-site time scale, in units of $1/J$, is of order $\sqrt L$, $\sqrt{L/\log L}$ or $L^{1-\alpha}$ according as $\alpha<1/2$, $\alpha=1/2$ or $\alpha>1/2$. For a whole fixed block of at least two spins the scale is $L^{1-\alpha}$ throughout. When $r_{+-}=0$ the distance vanishes identically. This is a statement about a time average of the **instantaneous squared distance**, not convergence at individual late times. It includes intervals much longer than the initial decay, without removing recurrences by assumption.

Here is an entry-by-entry proof. For $s\ne t$ write $\delta_i=s_i-t_i$, $d_0=\sum_i\delta_i$ and $b_{j,L}=\sum_i\delta_i d(i,j)^{-\alpha}$ outside the window. Only the centered field contributes to the absolute value. Set
$$
 R_L=\begin{cases}\sqrt{H_L}& d_0\ne0,\ \alpha\le1/2,\\1&\text{otherwise},\end{cases}
 \qquad V_L=R_L^{-1}\sum_{j\notin S} b_{j,L}(\xi_j-a).
$$
Writing $\phi_L(v)=\mathbb E e^{ivV_L}$, the time-averaged squared entry, divided by the squared initial modulus when nonzero, is
$$
                 U_L^{-1}\int_0^{U_L}|\phi_L(v)|^2\,dv,\qquad
                 U_L=JT R_L/N_L. \tag{9}
$$

The variables $V_L$ have bounded variances and converge in law to an atomless distribution:

* For $d_0\ne0$ and $\alpha\le1/2$, subtract $d_0 d(1,j)^{-\alpha}$ from the unscaled coefficients. The error is $O_k(d(1,j)^{-1-\alpha})$ away from the fixed window by the triangle inequality for distances and the mean value theorem. Its squared norm is bounded. Removing the finitely many window sites from the row costs a bounded sum of squares. Thus the variance converges to $(1-a^2)d_0^2$ and the largest summand tends to zero in absolute value. The limit is normal by the bounded triangular-array central limit theorem (equivalently expand each characteristic function to second order and sum the cubic errors).
* If $d_0=0$ or $\alpha>1/2$, embed the ring in integer coordinates about site 1, choosing one representative of each site at minimum distance from 1. Extend the coefficients by zero. They converge in $\ell^2$ to $\sum_i\delta_i|i-j|^{-\alpha}$ outside $S$, zero on $S$. Indeed the preceding error bound suffices when $d_0=0$, and the general $O_k(d(1,j)^{-\alpha})$ bound suffices for $\alpha>1/2$. Coupling the signs on the integer line gives convergence of the centered sum in mean square. The earlier Vandermonde argument gives infinitely many nonzero limiting coefficients on one side. Conditioning on everything except any $n$ such signs bounds every atom by $O_a(n^{-1/2})$ by the fair-coin argument. The limit is atomless.

If $U_L$ has a bounded subsequence, a uniformly positive part of (9) survives on it because $\operatorname{Re}\phi_L(v)\ge1-v^2\mathbb E V_L^2/2$ near zero. If $U_L\to\infty$, use an independent copy $V'_L$. Bounding the time window by a Gaussian, as a variant of the local frequency-interval method in [PC-10802](https://github.com/OpenRSI-Foundation/physics-commons/issues/2623), gives
$$
 \frac1{U_L}\int_0^{U_L}|\phi_L(v)|^2\,dv
 \le e^{1/2}\sqrt{2\pi}\,\mathbb E e^{-U_L^2(V_L-V'_L)^2/2}.
$$
For each fixed $\delta>0$ the last expectation is bounded by $\Pr(|V_L-V'_L|\le\delta)+e^{-U_L^2\delta^2/2}$. Take the upper limit using weak convergence on the closed interval, then decrease $\delta$ to zero. The limiting collision probability is zero. This only uses the time-window technique, with no few-particle assumption.

For a single site, $d_0$ is nonzero in every off-diagonal entry. For $k\ge2$ the swap $+-, -+$ with equal spectator signs gives $d_0=0$ and has nonzero initial modulus. Positivity and $r_{+-}\ne0$ guarantee both diagonal factors are positive. Every remaining entry relaxes on the same or a shorter scale. Finite-dimensional norm comparison now proves (8). The same criterion holds with the finite-size time-averaged state as the reference by the preceding trace-norm estimate.

For instance when $\alpha\le1/2$ the diverging ratio $\sqrt{H_L}$ separates the one-site scale from the swap scale. For $N_L/\sqrt{H_L}\ll JT\ll N_L$, the one-site squared distance vanishes on average. The swap remains coherent uniformly on this interval since the centered field has bounded unscaled variance, and the mean and internal phases of the two-site swap cancel by reflection. The separation of time scales for specific correlations is familiar from [van den Worm et al.](https://arxiv.org/abs/1209.3697) and [Kastner and van den Worm](https://arxiv.org/abs/1403.4187). Equation (8) addresses a necessary and sufficient condition for the entire reduced state in the stated mean-square sense.
