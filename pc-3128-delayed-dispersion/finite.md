# A finite, deliberately conservative separation test

A check on [the main construction](delayed.md), independent of taking a weak limit. Take $j\ge64$, $c=1$, $T=1$, $s=1/4$, $H(v)=\sin(2\pi v)$. Choose the bump with $\int G\ge1/4$, e.g. any smooth cutoff equal to one on $[-1/4,1/4]$. For each good endpoint,
$$
 \left|\mathbb E e^{2\pi i X_s}\right|<3/4.                    \tag{9}
$$
Here $X_s$ is the actual first position coordinate. A deterministic position would give modulus one. Good endpoints have measure greater than $0.998$ for these $j$. The scales are enormous. This is a finite analytic inequality, not a feasible direct numerical simulation.

Put $\eta=1/128$, $J=[\tau+\eta/2,\tau+\eta]$, $S=LD^2=j^{28}$, $e_j=j^{-8}$. For shifts of a good starting phase by at most $2w$, write $d'$ for the current distance. Then $d_m\ge D$ and $(d'\pm1/L)/d_m$ is in $[1-3/j^2,1+3/j^2]$. In each heat estimate the exponent advantage is at least $S/512$. Indeed
$$
 \frac{(1-3/j^2)^2}{4(\tau-\eta)}-\frac1{4\tau}>\frac1{512},
 \qquad
 \frac1{4\tau}-\frac{(1+3/j^2)^2}{4(\tau+\eta/2)}>\frac1{512}.
$$
On the early interval the Gaussian integral in §3, summed over copies, gives $k_m\epsilon B\le 16 e^{-S/512}$. To check the factor, group the distances by the two half-lines of images. Beyond the first copy on either side each further distance increases by one, so the tail is dominated by a geometric series of ratio $e^{-L/4}$. The time prefactor times the nearest exponential is increasing up to $\tau-\eta$.

On $J$ the nearest gradient is at least $\sqrt L\,d'\exp[-L(d'+1/L)^2/(4r)]/64$ by the mass bound, $d'-1/L\ge d'/2$ and $r\le1$. All other terms combined have absolute gradient at most $100\sqrt L\exp[-L(1-d'-1/L)^2/(4r)]$ by the same two half-lines, bounding derivative weights by $2(n+2)$ for the $n$-th copy on each side after excluding the nearest. Their ratio to the nearest is at most $6400j^2 e^{-LD/4}<1/2$. Thus $k_m\epsilon|\partial_\theta B|\ge e^{S/512}$ on $J$ since $\sqrt L D/128>1$. Convexity holds as in the main proof.

In §4 use a tent on $J$ of height $1/32$, with $\int |h'|^2=1$ and $\int h=1/16384$. The piecewise linear tent is a valid Brownian covariance direction. Restrict the independent remainder to supremum at most $2j^4$ and the scalar to $|\xi|\le j^4$. The omitted probability is at most $6e_j$ by $\mathbb E\sup|W|^2\le4$ and $\mathbb E\xi^2=1$. The shift is at most $5j^{-12}<w$. Every nonzero harmonic then has absolute phase derivative at least $e^{S/512}/(16384\sqrt L)$. Integration by parts with the normal density costs at most four times its inverse, less than $e_j$. In particular the full nonzero harmonic moduli are at most $8e_j$, uniformly over the order.

For starts within $w$ of a good phase the probability of leaving the larger $2w$ neighborhood is at most $4e_j$ by the same Brownian bound. On the early interval, in the representation (7), the expected phase change multiplied by $2\pi$ on the event of staying in the neighborhood is at most $e_j$. This uses $2\pi(16e^{-S/512}+4\sqrt2\, k_m\sqrt\nu)<e_j$, allowing the Brownian supremum twice. Hence the two errors in (8) are at most $9e_j$ and $16e_j$, respectively, after allowing $8e_j$ for changing the terminal observable off the plateau.

Now apply the estimates to the actual path, including the additional early phase change from time zero. Its probability of leaving the inner $w$ neighborhood is at most $4e_j$. Integrating as in §6 bounds the expected absolute error in the lifted longitudinal position by $4\eta+100e_j$ relative to the formula (1) with $\Theta$ replaced by $\Theta_j$. Here the force error and the longitudinal Brownian term together cost less than $e_j$, by $4\pi^2\nu+4\pi\sqrt{2\nu}+\sqrt{2\nu}<e_j$.

The function $\exp[-i(\pi/2)\sin(2\pi v)]$ has absolutely summable Fourier coefficients of total absolute sum at most $\exp(\pi/2)<8$, by the exponential series. Its constant coefficient is real by symmetry, between $1-\pi^2/16>0$ and $1-\pi^2/16+\pi^4/1024$ by the cosine bounds through degrees two and four. The true modulus in (9) is thus at most
$$
 1-\pi^2/16+\pi^4/1024+64e_j+2\pi(4\eta+100e_j)<3/4 .
$$
The [rational checks](delay_check.py) verify the margins with conservative bounds. Exponentials are never evaluated at astronomical arguments. The checks supplement the analytic estimates.
