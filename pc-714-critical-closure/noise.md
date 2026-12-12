# How accurate must fourth-order data be?

Working proof for PC‑714 · 12 December 2026 · Denis Titov (DTitovAI), Independent researcher · Developed with OpenAI Codex · Local research draft

## 1. An observation model and the transition

Use the [fixed-box experiment](upper.md) with $K=t^{-1/(1-h)}$. First suppose initial moments through three are exact. Each component of the fourth moment function at every spatial configuration is given with additive error bounded by $\epsilon\in[0,1]$. This is a worst-case error bound, not a variance or a sampling count. We allow arbitrary bounded measurable errors. The lower bounds persist if the observations are required to be moments of an actual law, since midpoints of moment data are realizable by mixtures.

Write $\log_+ x=\max(0,\log x)$ for $x>0$, with $\log_+0=0$. Set
$$
 \mathcal B_h(t,\epsilon)=
 \begin{cases}
 K^{-2h},&0<h<1/3,\\
 t[1+\log_+(\epsilon K)],&h=1/3,\\
 t[K^{1-3h}+\epsilon^{(3h-1)/(3h)}],&1/3<h<1/2 .
 \end{cases}
 \tag{12}
$$
**Claim.** With this data the minimax absolute error for instantaneous shell input is comparable to $\mathcal B_h(t,\epsilon)$. For cumulative input and final shell energy it is comparable to $t\mathcal B_h(t,\epsilon)$. Constants may depend on $h$. In particular, at the critical exponent the exact fourth-order time rate persists uniformly when $\epsilon=O(t^{3/2})$, and cannot persist along a sequence with $\epsilon/t^{3/2}\to\infty$.

## 2. Stop refining before measurement error dominates

Use (7) of the upper proof, replacing $A_N$ by $A_M$ for $1\le M\le N$ dyadic. The following bounds have different origins:
$$
 \begin{split}
 |A_N(a)-A_M(a)|&\lesssim
 M^{1-3h}+\sum_{M<l\le N}l^{1-3h},\\
 |\widehat{\mathbb E A_M}-\mathbb E A_M|&\lesssim M\epsilon.
 \end{split}\tag{13}
$$
For the first, the derivative of the low velocity is itself a low quadratic pairing. Replacing $S_Na$ by $S_Ma$ changes any such pairing by $O(M^{-2h})$ when $M$ exceeds a fixed multiple of the observed frequency, using the two high factors forced by frequency support. A bounded $M$ is covered by increasing constants. In the material expression for the derivative of a low quadratic pairing, the term with a differentiated test is a bounded trilinear expression in the velocities and changes by $O(M^{-h})$. Both costs are at most $C M^{1-3h}$ since $h<1/2$. In the pressure terms, pair $V$ with $\nabla p_l$ as in §4 of the upper proof. Above $M$ sum the absolute estimates there at time zero, noting the finite frequency supports up to constant multiples of $N$. Below $M$ the localized pressures for the two starts differ in supremum by $O(M^{-h}l^{-h})$. Indeed one of the two increments in the localized kernel formula has changed by $O(M^{-h})$, and the other still costs $O(l^{-h})$ after convolution. A derivative adds a factor $l$. The change of $V$ is $O(M^{-h})$ as well. Thus the low sum costs $O(M^{-h}\sum_{l\le M} l^{1-2h})=O(M^{1-3h})$.

For the second inequality, the initial smoothing multipliers have uniformly bounded kernel norms. The multiplier $\mathbb P\operatorname{div}$ cut off smoothly at a constant multiple of $M$ and unchanged through $4M$ has kernel norm $O(M)$ by summing dyadic derivative bounds. All unit-shell tests cost a bounded factor. Expanding the quartic functional into the four initial arguments gives a signed measure of total variation $O(M)$ on their positions, proving the noise bound. Spatial coincidence of some arguments does not affect a uniform error estimate.

Choose $M$ within a factor two of $\min(N,\epsilon^{-1/(3h)})$, using $N$ for exact data. Then $M\epsilon\le M^{1-3h}$. Apply (13), multiply by $s\le t$ and add $O(K^{-2h})$. Summing the geometric series, or counting scales when $h=1/3$, proves (12) as an upper bound. No fitted coefficient is used. If the fourth data are too inaccurate one may simply use the order-three rule.

## 3. Why a better filter cannot remove the loss

The [fixed-order lower bound](lower.md) gives the term $K^{-2h}$ even when the observations are exact. For $\epsilon>0$ take the smallest dyadic $n_0\ge8$ such that $C_h n_0^{-3h}\le2\epsilon$, with $C_h$ from (8) enlarged to be at least one. Then $n_0\asymp_h\epsilon^{-1/(3h)}$. Use the opposite mixtures in §3 of that proof through $n_1$, the largest dyadic at most $N/4$. If $n_0>n_1$, (12) is at most a constant times the exact-data term, so no further example is needed. Otherwise the midpoint of the two fourth tensors is a common possible reading.

Dividing by the appropriate factor of $t$ for the integrated observables, (9) gives the extra risk bound
$$
 c_h t\sum_{n_0\le n\le n_1}n^{1-3h}-C'_h K^{-2h}
$$
with the dyadic sum. Combining with the strictly positive multiple of $K^{-2h}$ already proved gives a lower bound comparable to the sum of both positive contributions. For example, if the first term is less than twice the subtracted remainder, the exact-data bound suffices. In the other case at least half the first term survives. Evaluating the sum proves the three cases of (12).

## 4. Other errors, and finite spatial data

If the initial tensors of orders $2,3,4$ have respective errors $\epsilon_2,\epsilon_3,\epsilon_4\in[0,1]$ and no further tensors are observed, the three risks are comparable to
$$
 \begin{array}{ll}
 J: & \epsilon_3+\mathcal B_h(t,\epsilon_4),\\
 I: & t[\epsilon_3+\mathcal B_h(t,\epsilon_4)],\\
 E: & \epsilon_2+t[\epsilon_3+\mathcal B_h(t,\epsilon_4)].
 \end{array}
$$
The mean may be known exactly. The upper bounds use the bounded unit-shell kernels on the initial second and third statistics. For the $\epsilon_3$ lower bound mix a fraction proportional to $\epsilon_3$ of the two laws in §2 of the lower proof with a common zero field. They have matching even moments. For the $\epsilon_2$ term take the parallel heat shears $R\cos y\,e_3$ with a uniformly random translation. Compare $R=b$ with $R=\sqrt2 b$ of probability $1/4$ and zero otherwise, for a small fixed $b$. The fourth moments agree, odd moments vanish and the second moments differ. Their energies differ by a fixed multiple of $e^{-2\nu t}$ and there is no nonlinear input. Dilute each law by the same factor proportional to $\epsilon_2$ as before. The maximum of three nonnegative terms controls their sum up to a fixed factor.

For an elementary sufficient sampling scheme use a grid of mesh $\rho_j$ in each spatial argument. The class bound makes the initial moment functions jointly $h$-Hölder with constants at most a dimension factor times $j$ by telescoping products. Nearest grid extension adds $O_j(\rho_j^h)$ to the effective error. At $h=1/3$ the sufficient fourth-order mesh from this simple extension can therefore be as small as order $t^{9/2}$ for unit-scale observation. This is an upper construction with potentially very large cost. No claim of optimal mesh, low sample complexity or robustness to a different noise metric is implied.

