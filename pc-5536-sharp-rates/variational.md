# An exact scalar optimization with unrestricted finite support

There is also a converse to the two budgets in the strip proof once the local support cap is allowed to grow. It explains the role of multiple levels. Keep $g,v>0$ fixed, set $w=\min(g,v)$ and $K_*=g/w$. Use $0\le t<1$ first.

**Theorem D.** The supremum over all finite support dimensions is
$$
 \sup_{d\ge2} R_\alpha(g,v,d)
   =2w\sup\left\{\left|\sum_{j=1}^m c_j L_t(jh)\right|:
   \ \sum_{j=1}^m |c_j|\cosh(jh)\le K_*,
    \quad \sup_{r\in\mathbb R}\left|\sum_{j=1}^m c_j\sin(jr)\right|\le1\right\}.    \tag{5}
$$
Here the outer scalar supremum is over finite $m$, real $c_j$ and $h>0$. Only one frequency grid at a time is needed. For $t=1$ both sides equal $2g$, by the endpoint examples of [the joint bounds](joint.md) and a single frequency tending to infinity with coefficient $K_*/\cosh h$. This is a variational equality, not a closed-form evaluation for general intermediate cap ratios.

**Upper bound.** The pairs in (1) of [the sharp bound](sharp.md) give finitely many positive real frequencies after combining equal ones and dropping zeros. The hyperbolic cost bound and the uniform sine bound follow from (2) and Section 1 of the joint bounds. To pass to a grid, express the frequencies as $m_j\cdot\beta$ for integer vectors $m_j$ and rationally independent real entries of $\beta$. This follows by choosing a rational basis and clearing denominators. The supremum of the sine polynomial along $r\beta$ is its supremum on the whole torus. Indeed the continuous time averages of nonconstant characters vanish by rational independence, so trigonometric approximation gives the Haar average for continuous functions and the orbit is dense. Replace $\beta$ by vectors with rational entries tending to it. The supremum can only decrease. For all sufficiently close approximations all frequencies stay positive, their cost and objective converge, and a factor tending to one restores the cost bound if necessary. Clear denominators again and fill absent terms with zeros. This proves the desired upper bound.

**Realization.** Fix an admissible finite sine polynomial. Use levels $\ell=0,\ldots,M$ with $M\ge m$ and sizes
$$
             n_\ell=\lceil B e^{2\ell h}\rceil ,
$$
where $B$ will tend to infinity first. Let $u_\ell$ be the uniform matched vector on each level as in Theorem C. Take
$$
 V=\frac{iw}{2}\sum_{j=1}^m c_j
       \sum_{\ell=0}^{M-j}(|u_\ell\rangle\langle u_{\ell+j}|-
                            |u_{\ell+j}\rangle\langle u_\ell|).
$$
On the span of these vectors this is a finite interval compression of a convolution on $\ell^2(\mathbb Z)$ with Fourier multiplier $\pm w\sum_j c_j\sin(jr)$, proving $\|V\|\le w$. Off this span it is zero. For each column at level $\ell$ the absolute sum is at most
$$
 \frac w2\sum_j |c_j|\left(\sqrt{n_{\ell+j}/n_\ell}+\sqrt{n_{\ell-j}/n_\ell}\right)
$$
with absent terms omitted. The maximum is at most $g+o(1)$ by the first budget, and the column-sum proof in Theorem C applies to arbitrary spectators. A scalar correction tending to one gives both caps exactly as inequalities.

Choose $x_i=1/\sqrt{(M+1)n_\ell}$ on each level. Then $\log(x_i/x_{i'})$ across $j$ levels tends to $jh$. Summing the oriented pairs in (1), the rate tends as $B\to\infty$ to
$$
            2w\left|\sum_{j=1}^m c_j\frac{M+1-j}{M+1} L_t(jh)\right|.
$$
Sending $M$ to infinity proves (5). All constructions before taking the two suprema are finite matrices on ordinary tensor product spaces.

**A solved interval of cap ratios.** Let $y_t$ be the maximizer in Theorem A for $t<1$. Whenever $1\le K_*\le\cosh y_t$, the spectral answer $gC_t$ remains exact in the supremum over support sizes. Use $h=y_t$, $c_1=K_*/\cosh y_t$. The second budget holds and the first is saturated. The matching upper bound is Theorem A. For $v\ge g$ this agrees with the attained two-qubit value without taking a supremum over dimensions.
