# The same link can occur in both observables

## Theorem 3

In [Theorem 1](finite.md), **drop the disjointness requirement entirely**. For a forest of spin pairs with nonnegative rank-one (or zero) links and internal ferromagnetic interactions, any two polynomials with nonnegative coefficients in all the internal overlaps $x_i$ and the full link observables $Y_e$ have nonnegative covariance. The exponents on an edge in the two observables can be arbitrary and overlapping. There is no size, strength or degree restriction for this statement. Each $Y_e$ is a nonnegative linear combination of up to four ordinary cross overlaps. The result does not isolate any one of those four observables on a general dense link.

### Why the direct termwise proof must be modified

Let $D_s(k)=\prod_e (2k_e)_{\underline{s_e}}/\lambda_e^{s_e}$ with the conventions of Theorem 1, initially for positive $\lambda_e$. Even for $s_e=t_e=1$ the factor $(2k_e)(2k_e-1)$ is smaller than $(2k_e)^2$. We will compare normalized measures and their masses separately. Write $\pi$ for the normalized unmarked count law from Theorem 1. Put
$$
 B_s=\mathbb E_\pi D_s,\qquad
 \pi_s(k)=\pi(k)D_s(k)/B_s,\qquad
 P_p(k)=\prod_i M_i(p_i;k).
$$
Delete links whose end vector is identically zero. An insertion on such a link makes the monomial zero. For the remaining links $0<B_s<\infty$ by the series. The exact expansion gives
$$
 \mathbb E[x^p Y^s]= B_s\, \mathbb E_{\pi_s} P_p,\qquad B_s=\mathbb E[Y^s]. \tag{1}
$$

### First comparison, the mass

The marginal distribution of the internal overlaps is associated for coordinatewise increasing functions. Indeed one can sample $k\sim\pi$ and then sample independent overlaps from the site laws in Theorem 1. Under an increment of one count the affected marginals increase stochastically since the likelihood factor $L_{ie}$ is increasing. Conditional means of increasing functions therefore increase in the counts. Given counts, the overlaps are associated by independence and the elementary one-dimensional inequality applied successively. Association of $\pi$ and total covariance prove the assertion.

Now instead condition directly on the overlaps in the original interacting model. The $Y_e$ are conditionally independent. Each has the law of $R t$ with $R=\sqrt{L_{ie}(x_i)L_{je}(x_j)}$, under the tilt $e^{\lambda_e R t}d\mu(t)$ after normalization. All power moments are nonnegative and any two powers have nonnegative covariance, by the same absolute-value and sign argument as for a site. Each power moment increases with $R$. Indeed it is $R^k$ times the tilted $k$-th moment of $t$, whose derivative with respect to the tilt parameter is the covariance with $t$. This also covers $R=0$ by continuity. Hence $\mathbb E[Y^s\mid x]$ is a nonnegative increasing function of the overlaps, and
$\mathbb E[Y^{s+t}\mid x]\ge \mathbb E[Y^s\mid x]\mathbb E[Y^t\mid x]$.
Association of the overlaps gives
$$
 B_{s+t}\ge B_s B_t. \tag{2}
$$

### Second comparison, the normalized measures

Each $\pi_s$ is associated. Its support is the rectangular set $2k_e\ge s_e$ for every $e$. The ratio inequalities from Theorem 1 are unchanged on the support by multiplying by one-variable factors. The same finite-box proof applies. Relative to $\pi_s$, the unnormalized weight for $\pi_{s+t}$ is
$$
 \prod_e (2k_e-s_e)_{\underline{t_e}}/\lambda_e^{t_e}.
$$
It is nonnegative and increasing on the support, including its zero part. By association, $\pi_{s+t}$ dominates $\pi_s$ on increasing functions, and similarly dominates $\pi_t$. One may truncate increasing weights first and use monotone convergence.

Finally the functions $P_p,P_q$ are nonnegative and increasing and $P_{p+q}\ge P_p P_q$. Thus
$$
\begin{aligned}
 \mathbb E[x^{p+q}Y^{s+t}]
 &\ge B_{s+t}\,\mathbb E_{\pi_{s+t}} P_p\,\mathbb E_{\pi_{s+t}} P_q\\
 &\ge B_s B_t\,\mathbb E_{\pi_s} P_p\,\mathbb E_{\pi_t} P_q
 =\mathbb E[x^pY^s]\,\mathbb E[x^qY^t].
\end{aligned}
$$
Pass to zero couplings by continuity with the link vectors held fixed. Bilinearity gives the polynomial assertion. This proof uses two different conditional distributions. Treating the original link directions as independent after fixing the expansion counts would not justify the mass step.

### A finite test in the requested observable class

On four sites, use the pairs $(0,1),(2,3)$ with internal couplings $1/64$ on each. Set
$Y=X_{02}+3X_{03}+2X_{12}+6X_{13}$ and use weight $\exp((X_{01}+X_{23}+Y)/64)$.
The probes are $X_{01}Y$ and $X_{23}^2 Y$, normalized by 12 each. Both contain the same dense link. Each has four terms. All six physical couplings are positive, so the graph is $K_4$. The rank-one condition is on the cross matrix alone. The official program can verify this instance. It cannot certify the general theorem.
