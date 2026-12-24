# 6. Local decay on quotients and sharp control of small spectral weights

For a non-simply-connected global form use the faithful action of [section 1](1-sectors.md) on that group. No comparison with the universal cover is needed. Take as input a linear family of exactly vacuum-centered local representatives total in the specified continuum sense. Assume finite ordered upper limits of their squared norms, separately for every vector including linear combinations. Producing the family is a separate input. No uniform bound on its unit sphere is assumed.

In this section $\rho$ is a scalar decay factor. Fix $\tau>0$, take $n=\lceil\tau/a\rceil$, let $\rho=e^{-\Delta\tau}\in(0,1)$ and, for each representative, use its spectral measure for $T^n$,
$$
 c_j=\langle\psi,T^{nj}\psi\rangle=\int_0^1 x^j\,d\mu,\quad M=c_0,\qquad
 L_J=\max_{0\le j\le J}(c_{2j+1}-\rho c_{2j})_+,\quad L_\infty=\sup_J L_J.
$$
All upper limits below take the mesh to zero before increasing the physical volume, precisely $\limsup_k\limsup_N$. The following are equivalent for this common $\Delta$.

* The local inequality of YM-E7 at every positive physical time on this family.
* Each vector has ordered upper limit zero of $\mu([s,1])$ for every $\rho<s<1$.
* Each vector has ordered upper limit zero of $L_\infty$.

In fact the first gives the tail bound $(\rho/s)^j\limsup_k\limsup_N M$ by using fixed times $j\tau$. Send $j$ to infinity after those limits. The tail condition gives the first assertion since $x^{m/n}\to x^{t/\tau}$ uniformly on $[0,1]$ when $ma\to t>0$. Split at $s$ and then take $s\downarrow\rho$. The same split bounds $L_\infty$ by $(s-\rho)M+\mu([s,1])$. Conversely for any $j\le J$,
$$
 \mu([s,1])\le\frac{L_J+M b_j}{(s-\rho)s^{2j}},\qquad
 b_j=\rho^{2j+1}\frac{(2j)^{2j}}{(2j+1)^{2j+1}}. \tag{18}
$$
Use $0^0=1$. The maximum of $(\rho-x)x^{2j}$ on $[0,\rho]$ is $b_j$. The positive part of the integral on $[s,1]$ has the displayed lower factor. Take ordered limits with fixed $j$, then let $j$ grow. Also
$$
                  0\le L_\infty-L_J\le M b_J .
$$
For any later index the positive integral over $x>\rho$ is at most the one at $J$, which is at most $L_J+M b_J$. Thus one can substitute any cutoff tending to infinity at fixed volume as the mesh decreases.

## Optimal order of the finite error

Normalize $M=1$ for this paragraph only. Fix $\rho<s<1$, put $\theta=\log s/\log\rho$, $h=-\log\rho$, $\ell=\log(1/\epsilon)\ge2$, and take
$$
 J=\left\lceil\frac{\ell-\log\ell}{2h}\right\rceil.
$$
If $L_J\le\epsilon$, then
$$
 \mu([s,1])\le\frac{1+2h\rho}{s^2(s-\rho)}
                \epsilon^{1-\theta}\ell^{-\theta}. \tag{19}
$$
Indeed $\rho^{2J}\le\epsilon\ell$, $1/(2J+1)\le2h/\ell$ and $s^{-2J}\le s^{-2}(\epsilon\ell)^{-\theta}$. Use (18). Measurement errors can be included by bounding each signed difference from above.

Even knowing $L_\infty$ does not improve this order over positive spectral measures. For integers $m\to\infty$ put
$$
 y=\rho\frac{2m}{2m+1},\qquad
 \frac{w}{1-w}=\frac{\rho-y}{s-\rho}(y/s)^{2m},\qquad
 \mu=(1-w)\delta_y+w\delta_s .
$$
Signed differences are nonpositive through $m$ and zero there. At $m+1$ they equal $w(s-\rho)s^{2m}(s^2-y^2)$, and at all later tests they are bounded by $w(s-\rho)s^{2m}$. Hence $\epsilon=L_\infty\asymp\rho^{2m}/m$ and $w\asymp(\rho/s)^{2m}/m\asymp\epsilon^{1-\theta}(\log(1/\epsilon))^{-\theta}$. These are centered measures on the product of two symmetric two-state Markov chains of contrasts $y,s$, using the two normalized sign coordinates with coefficients $\sqrt{1-w},\sqrt w$. This sharpness concerns the spectral inference only.

The distinction from a full gap is essential. In the same model take $(1-1/N)\delta_{\rho/2}+N^{-1}\delta_{1-1/N}$ on a selected vector. Its slow weight disappears, yet late-time ratios at each fixed regulator approach $1-1/N$. This example concerns a vector test. A continuum totality assertion would require checking the entire proposed family.

## Unknown normalization

Given centered representatives, one can evaluate the test with a raw periodic Wilson trace. Put $U=Z[1]\,(nK)^{1/K}$ with the argument denoting the period. Equation (4) gives $1\le U/\lambda_0^n\le e^{A_*/K}$. Replacing $c_j$ by $\langle\psi,S^{nj}\psi\rangle/U^j$ changes it by at most $jMA_*/K$, and changes $L_J$ by at most $(4J+1)MA_*/K$. This controls approximation of the normalization. It supplies neither centering nor totality. See also [section 7](7-ratios.md) for the full norm alternative.
