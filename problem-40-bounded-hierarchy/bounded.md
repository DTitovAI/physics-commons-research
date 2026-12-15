# A stronger hierarchy with the physical temperature range

Keep the notation of the [rank theorem](proof.md). The steady advection-diffusion equation has $0\le T\le 1$ by the maximum principle, also obtained by testing with the positive parts above one and below zero. This gives a **strictly stronger exponent for every $m\ge2$**. The strengthening below is the main result for physical flows.

**Theorem 3.** For actual steady flows of horizontal rank at most $m$, or with at most $m$ distinct horizontal wavenumber magnitudes,
$$
 J\le 4\max(1,P^{\nu_m}),\qquad
 \nu_m=\frac{6(3^m-1)}{9\cdot3^m-5}.
$$
In the relaxation of Theorem 2 with the extra pointwise constraint $0\le T\le1$, the supremum is also at least $cP^{\nu_m}$ for all large $P$, with $c$ independent of $m$. The lower construction uses horizontal period one. As in Theorem 2, the lower assertion is only for the relaxation.

The first three exponents are $6/11,12/19,78/119$. For a fixed rank larger than one, the maximum principle therefore changes even the order of the best relaxed current. Indeed $6\cdot4^m+3>9\cdot3^m$ for $m\ge2$, which gives $\nu_m<\gamma_m$. For actual flows, $2/3-\nu_m=8/[3(9\cdot3^m-5)]$. Within a fixed power of a logarithm of the $2/3$ law, the necessary rank is now at least
$$
 \log_3\log P-\log_3(1+\log\log P)-O(1),
$$
and the second subtraction is unnecessary for a fixed positive fraction of $P^{2/3}$.

## 1. Testing current at an intermediate height

Take $J>4$ and $1\le t\le J/4$. Test at the two walls as for (4) of the main proof. The mean contributes at most $\sqrt{tJ}\le J/2$. On any horizontal slice $\|\theta\|_x\le1/2$, since the variance of a variable between zero and one is at most $1/4$. With a low/high split as in the main proof, integration of the clamped bound on $w_{\rm lo}$ gives
$$
 |\text{low contribution}|\le \frac{P K}{20\sqrt3\,t^{3/2}},\qquad
 |\text{high contribution}|\le \frac{P\sqrt J\,t}{k_0^2}.
$$
For the first coefficient integrate $s^{3/2}/(2\sqrt3)$ to $1/(2t)$, multiply by $t$ and use $\sqrt2$ for the two layers.

Thus for every such $t$ at least one frequency satisfies
$$
 5\sqrt3 J t^{3/2}/P\le k\le 2(Pt/\sqrt J)^{1/2}. \tag{8}
$$
Otherwise split all frequencies below the lower threshold from the rest, which must lie above the upper threshold. Both bounds would be strictly below $J/4$. This reasoning works also if the two thresholds cross.

Cover $[1,J/4]$ by the corresponding intervals in $t$. Extending from endpoint $t_{i-1}$ by one frequency as before gives
$$
 t_i\le \left(2/(5\sqrt3)\right)^{2/3} P J^{-5/6} t_{i-1}^{1/3}.
$$
Starting at one, reaching $J/4$ requires $P J^{-5/6}>1$ and gives $J/4\le (P J^{-5/6})^{a_m}$ where $a_m=(3/2)(1-3^{-m})$. Solving gives the upper bound since $a_m/(1+5a_m/6)=\nu_m$.

## 2. Construction with a floor on velocity amplitudes

Here all implicit constants are absolute. Design at a reduced parameter $Q=P/K_*$ for a sufficiently large fixed $K_*$ to be specified by inequalities below. Define
$$
 B=Q^{\nu_m},\qquad S=Q/\sqrt B,\qquad \epsilon=\sqrt{B/S}\le1,\qquad U=S/\epsilon.
$$
These choices give $B=U^{1-3^{-m}}$ and $S^2/Q^2=1/B$. Cap the construction at $l=\min(m,\lceil\log_3\log U\rceil)$ and allocate
$$
 S_i=16^{i-l}S,\qquad t_0=1,\qquad t_i=(S_i/\epsilon)^{2/3} t_{i-1}^{1/3}.
$$
For large $Q$, $S_1$ tends uniformly to infinity because $16^{l-1}$ is at most a fixed power of $\log U$. The $t_i$ increase by factors at least four, since $t_{i-1}\le S_{i-1}/\epsilon$ for $i\ge2$. Geometric summation gives
$$
 16^{-1/2} e^{-1} B\le t_l\le B,\qquad \sum S_i\le16S/15.
$$
Indeed $\sum_{j\ge0}2j/3^{j+1}=1/2$, and truncating loses at most a factor $e$. We will also need $t_i\le S_i\epsilon^2$ throughout. The ratios $r_i=t_i/S_i$ obey $r_i^3=r_{i-1}/(16\epsilon^2)$ for $i\ge2$. Starting with $r_1^2=S_1^{-2/3}\epsilon^{-4/3}\le1/(16\epsilon^2)$ for large $Q$, they increase toward their positive fixed point. Hence $r_i\le r_l\le B/S=\epsilon^2$.

Use the same cosine and sine construction as in section 3 of [the rank proof](proof.md), with $d_i=1/t_i$, but make the switches and final cutoff on $[d_i,5d_i/4]$. Again choose $k_i$ by rounding $\sqrt{S_i t_{i-1}}$ upward to a multiple of $2\pi$. These frequencies are distinct, with rounding factors at most two. Now
$$
 k_i^2 d_{i-1}\le4S_i,\qquad
 \frac{\epsilon^2}{k_i^2 d_i^3}\le S_i,\qquad
 \frac1{k_i d_i^2}\le\frac{\sqrt{S_i t_i}}{\epsilon}\le S_i. \tag{9}
$$

Replace the old $g_i$ by a smooth amplitude comparable to $\max(\epsilon,\min(\sqrt{k_i s},1))$. For example use
$$
 g_i(s)=\sqrt{\epsilon^2+\chi(k_i s)},
$$
where a fixed smooth nondecreasing $\chi$ equals its argument on $[0,1/2]$ and one on $[1,\infty)$. This keeps $g_i$ constant at mid-height. The derivatives through order two are bounded by $C_j g_i s^{-j}$, and the reciprocal has the corresponding bounds. The quadratic partition is unchanged by the floor since the scalar still uses $1/g_i$.

For $k_i s\le1$, the mode cost density for the unscaled velocity and scalar in the main proof is bounded by
$$
 C\left[\frac{g_i^2}{k_i^2 s^4}+\frac1{g_i^2 s^2}\right]
 \le C'\left[\frac{\epsilon^2}{k_i^2 s^4}+\frac1{k_i s^3}\right].
$$
For $k_i s\ge1$ the bound is $C k_i^2$. Integrating over each mode support and using (9) gives $\|\nabla u_0\|_2^2+\|\nabla\eta_0\|_2^2\le C S$. At most two profiles are active at any given height, so $\|\eta_0\|_\infty\le C/\epsilon$.

As before scale $u=\lambda u_0$ to $\|\nabla u\|_2=P$, $\eta=\eta_0/\lambda$. With $\delta=d_l$ the bounds are
$$
 \|\nabla\eta\|_2^2\le C S^2/P^2\le C/B,\qquad
 \|\eta\|_\infty\le C\sqrt S/(P\epsilon)=C/(K_* B)\le \delta/4.
$$
Here choose $K_*\ge4C$ in the sup-norm estimate, independently of rank and power. In the first construction, reciprocal amplitudes without the floor need not have this last property.

## 3. Checking the temperature pointwise

Let $f=\overline{w\eta}$, $p=\int f$ and $b=\int_0^{1/2}(1-f)$. By reflection symmetry $p=1-2b$. Also $\delta\le b\le5\delta/4$ since $f=0$ up to $\delta$, $0\le f\le1$ and $f=1$ from $5\delta/4$ to mid-height. For $\delta\le 1/100$, which holds uniformly for large $Q$,
$$
 1.9\delta\le 2\delta-4b^2\le V=\int(1-f)^2-4b^2\le 5\delta/2.
$$
Use $c_0=p/(\|\nabla\eta\|_2^2+V)$, so $c_0\delta\le1/1.9$. Use exactly the temperature from the main proof. In the lower half the distance of its mean from the hot value is
$$
 D(y)=1-\bar T(y)= y+c_0\left(\int_0^y(1-f)-2by\right).
$$
On $[0,\delta]$ the fluctuation vanishes, and $D$ increases linearly from zero to at most $\delta+c_0\delta<1$. On $[\delta,5\delta/4]$,
$$
 c_0\delta/2\le D(y)\le5\delta/4+5 c_0\delta/4<0.7.
$$
From there to mid-height $D$ is affine ending at $1/2$. Thus at every active height in the lower half both margins are at least $c_0\delta/4$. The reflected mean gives the same statement in the upper half. Since $|c_0\eta|\le c_0\delta/4$, the pointwise bounds follow.

The two averaged identities still hold exactly. They yield $J=1+p^2/(\|\nabla\eta\|_2^2+V)\ge c B\ge c' P^{\nu_m}$ with absolute constants. This proves the matching estimate in the bounded relaxation. The oscillating part of the local equation remains an independent constraint.
