# Strengthening a bond between two symmetrically coupled Ising spins

Denis Titov, independent researcher · 4 December 2026

In a finite zero-field ferromagnet with unit-rate single-site heat-bath dynamics, let $u,v$ have equal couplings to each other vertex. The common couplings may differ from vertex to vertex. We compare the gap as the $uv$ bond increases with the gap on the graph left after deleting the two spins. The comparison proves monotonicity at all strengths for several families containing cycles, including any number of unequally coupled triangles sharing the tested bond.

## The comparison

Write $H=G-\{u,v\}$, let $\tau$ denote its spins, and write $h_i=J_{ui}=J_{vi}\ge0$ for $i\in H$. An absent coupling has weight zero. The exterior interactions $K_{ij}\ge0$ are arbitrary. At tested bond strength $t$, the full probability $\mu_t$ of $(a,b,\tau)$ is proportional to

$$
\exp\!\left(\sum_{i<j\in H}K_{ij}\tau_i\tau_j+(a+b)\sum_{i\in H}h_i\tau_i+tab\right).
$$

Let $\gamma(t)$ be the full gap and $\gamma_H$ the rate-one gap of the zero-field model on $H$ with its own couplings. Take all couplings finite. In the following theorem $H$ is nonempty. When it is empty the two-spin gap equals $1-\tanh t$.

**Theorem.** For $0\le s<t$,

$$
\gamma(s)\ \ge\ \min\{\gamma(t),\gamma_H\}.
$$

In particular, $\gamma(s)\ge\gamma(t)$ if $\gamma(t)\le\gamma_H$. The inequality is strict if $\gamma(t)<\gamma_H$, or if $\gamma(t)=\gamma_H$ and the positive-coupling graph at $s$ is connected. Also, if $\gamma(s_0)\le\gamma_H$ at a single $s_0\ge0$, the gap is nonincreasing on $[s_0,\infty)$.

**Proof.** For an arbitrary probability $\rho$ on spin configurations, write its heat-bath Dirichlet form as a sum over unordered single-spin fibers $\{x,y\}$,

$$
\mathcal E_\rho(f)=\sum_{\{x,y\}} c(\rho(x),\rho(y))[f(x)-f(y)]^2,
\qquad c(A,B)=\frac{AB}{A+B},\quad c(0,0)=0.
$$

This follows by taking the conditional variance at each site. The formula extends to laws with zero masses. The identity $c(A,B)=\min_{z\in\mathbb R}\{Az^2+B(1-z)^2\}$ gives concavity in the two masses, including at the boundary. Soga used this concavity for the bond interpolation on the odd subspace in issue #104. We use the conditional measure on opposite twin spins as one endpoint and compute its form on an additional symmetry subspace. [Soga, PC-651](https://github.com/OpenRSI-Foundation/physics-commons/issues/104)

Let $p_t=\mu_t(a=b)$. The conditional laws on $a=b$ and on $a=-b$ both stay fixed as $t$ varies. Their probability ratio $p_t/(1-p_t)$ is a positive constant times $e^{2t}$. On $a=-b$ the two orientations have equal weight and the remaining spins have precisely the Gibbs law $\pi_H$, independently of the orientation. Call this conditional law $\nu$. With $\alpha=p_s/p_t\in(0,1)$ we have

$$
\mu_s=\alpha\mu_t+(1-\alpha)\nu,\qquad
\mathcal E_{\mu_s}(f)\ge\alpha\mathcal E_{\mu_t}(f)+(1-\alpha)\mathcal E_\nu(f).
\tag{1}
$$

There is a gap eigenfunction for $\mu_s$ that is increasing, odd under global spin reversal and invariant under swapping $u,v$. For completeness, the heat-bath semigroup preserves increasing functions by the common-uniform monotone coupling. Increasing functions span all functions on this finite cube (add a sufficiently large multiple of the total spin to any function). Choose a centered increasing function with nonzero projection onto the gap eigenspace. Under the semigroup for time $r$, followed by scaling by $e^{r\gamma(s)}$, it converges to a nonconstant increasing gap eigenfunction. Its odd part is still increasing. Averaging that part over the swap preserves the eigenvalue because the generator is swap invariant. Both operations preserve the strictly positive difference between its values at the top and bottom of the cube. Denote the resulting eigenfunction by $f$. The increasing-eigenfunction argument is due to Nacu. [Nacu, Lemmas 3–4](https://arxiv.org/abs/math/0305056)

On opposite twins, write $f(+,-,\tau)=f(-,+,\tau)=g(\tau)$. Oddness makes $g$ odd in $\tau$. Twin flips have zero conductance under $\nu$. The two remaining copies of the outside fibers each carry half the exterior conductance. Consequently $\mathcal E_\nu(f)=\mathcal E_{\pi_H}(g)\ge\gamma_H\nu(f^2)$. By oddness $f$ has mean zero under all three laws in (1). Applying (1) gives

$$
\gamma(s)\mu_s(f^2)\ \ge\
\alpha\gamma(t)\mu_t(f^2)+(1-\alpha)\gamma_H\nu(f^2).
\tag{2}
$$

The two squared norms on the right average to $\mu_s(f^2)$ with the same weights. This proves the displayed comparison. If $\gamma(s)\le\gamma_H$ and $\gamma(t)>\gamma(s)$, (2) is impossible because $\alpha\mu_t(f^2)>0$. Applying this implication successively at arbitrary strengths proves the assertion about $[s_0,\infty)$.

For strictness in (1), any single-twin flip joins an aligned state of positive $\mu_t$ mass to an opposite state of positive $\nu$ mass. Adding the latter mass to $\alpha\mu_t$ strictly increases $c$ on that fiber, and $c$ for $\nu$ there is zero. Thus (1) is strict whenever $f$ varies on any such fiber. If $\gamma(t)<\gamma_H$, (2) already gives strictness when $\nu(f^2)>0$. Otherwise $f$ vanishes on every opposite state and is nonzero on an aligned state, so it varies on a twin fiber.

If the positive-coupling graph at $s$ is connected, a nonconstant increasing eigenfunction must depend on every site. To see this, suppose it is independent of site $i$ and depends on neighbor $j$ with $J_{ij}>0$. Hold all other spins fixed at a choice where $\Delta_j f=f(\sigma_j=+)-f(\sigma_j=-)>0$. At any other updated site $k\ne i$, increasing spin $i$ changes the resampled mean of $f$ by the change in the plus-update probability at $k$ times $\Delta_k f$. All such products are nonnegative and the term at $j$ is strictly positive. The $i$-update term and the subtracted diagonal terms of the generator have zero change. This contradicts $Lf=-\gamma f$, whose right hand side is independent of $i$. Connectivity now proves dependence on a twin and hence strictness. $\square$

## Graphs on which the bond is monotone at all strengths

1. **Books of triangles and matchings.** Suppose the exterior has maximum positive degree one. A positive two-spin edge of strength $K$ has gap $1-\tanh K$, by applying the generator to the two individual spins, their sum and difference, and their product. An isolated spin has gap one. Tensorization gives $\gamma_H=1-\max_{ij}\tanh K_{ij}$, with the maximum taken as zero in an edgeless graph. In any full zero-field ferromagnet and for distinct $i,j$, put $r=\mathbb E(\sigma_i\sigma_j)$. Each of the two single-site terms in the Dirichlet form of $\sigma_i+\sigma_j$ is at most $1-r^2$, by predicting each spin from the other. Its variance is $2(1+r)$, so $\gamma(t)\le1-r$. At an exterior edge, writing $r_0$ for its correlation after deletion, $r=(r_0+\tanh K_{ij})/(1+r_0\tanh K_{ij})\ge\tanh K_{ij}$. Here $r_0\ge0$ follows, for instance, by expanding each bond as $\cosh K(1+\sigma_i\sigma_j\tanh K)$ and summing spins, which leaves nonnegative terms in numerator and denominator. Thus $\gamma(t)\le\gamma_H$. With no exterior edges, testing one spin also gives $\gamma(t)\le1=\gamma_H$. In particular $m$ triangles can share the edge $uv$, with any $m$ and arbitrary strengths $h_1,\ldots,h_m$ on their respective pairs of sides. For $m=2$ an arbitrary extra edge between the two exterior vertices is also allowed, even when $h_1\ne h_2$. With positive page couplings the comparison is strict, including from $s=0$.

2. **An exterior with a slow nonnegative linear observable.** Suppose a gap eigenfunction of $H$ is $\sum_i d_i\tau_i$ with every $d_i\ge0$. Extend it to the full graph by ignoring the two twins. With their arms initially zero its Rayleigh quotient is $\gamma_H$ for every fixed $t$. Adding the ferromagnetic arms one at a time can only decrease this quotient by Corollary 1.1 of Mike N. The variational principle then gives $\gamma(t)\le\gamma_H$. This includes all exteriors consisting of paths, cycles and isolated sites with arbitrary weights, by Corollary 1.2 there and Nacu's linear-mode result. The *full* graph can have vertices of arbitrarily high degree and arbitrarily many cycles. The matching case in item 1 has an independent proof above. [Mike N., Corollaries 1.1–1.2, pinned manuscript](https://github.com/mnewlin/physics-commons-pc651/blob/c7273826c8d430420bfa74aa0960ad791a6cef6f/PROOFS.md) · [Nacu](https://arxiv.org/abs/math/0305056)

3. **One or two contacts with an arbitrary exterior.** If all positive arms meet a single exterior site $w$, summing the twin pair contributes the constant $2e^t\cosh(2h_w)+2e^{-t}$ to the exterior weight. For any lifted function of the exterior, its variance is unchanged. Its Dirichlet form can only decrease, since conditioning a spin update on the twins as well can only decrease the average conditional variance. Testing an exterior gap eigenfunction gives $\gamma(t)\le\gamma_H$. The argument also covers two contact sites $i,j$ when $ij$ is a bridge in $H$: the multiplier is $2e^t\cosh(2h_i\tau_i+2h_j\tau_j)+2e^{-t}$. Up to a constant this is $e^{\kappa\tau_i\tau_j}$ with $\kappa\ge0$, since its aligned value is at least its opposite value. The same conditional-variance argument bounds the full gap above by the gap of $H$ with its $ij$ bond strengthened by $\kappa$. Soga's bridge theorem bounds the latter by $\gamma_H$. [Soga, bridge theorem](https://github.com/OpenRSI-Foundation/physics-commons/issues/104)

For an arbitrary nonempty exterior, the pair test in item 1 applied to the tested bond gives $\gamma(t)\le1-\tanh t$. Hence every $s<t$ satisfies the desired comparison as soon as $t\ge\operatorname{arctanh}(1-\gamma_H)$. Here $0<\gamma_H\le1$ by finiteness and the single-spin test. Earlier work obtained eventual monotonicity and the leading asymptotic for arbitrary edges. This exterior-gap threshold is a consequence of the twin comparison. [Soga, strong-bond supplement](https://github.com/OpenRSI-Foundation/physics-commons/issues/104#issuecomment-7375124130)

## Relation to the open question

The general conjecture asks about every edge of every finite zero-field Ising ferromagnet. The argument uses equality of the two attachments at each exterior vertex. The disconnected plateau in the accompanying checks also illustrates the role of connectivity in the strictness assertion. Previous PC-651 work includes arbitrary bridges, chords of a degree-two background, sufficiently weak backgrounds and four spins with equal cross bonds. The unequal page strengths, arbitrary number of pages, and the comparison with the graph obtained by deleting both tested endpoints are the contributions submitted here. Scientific priority for these claims is open to review. [Previous four-spin case](https://github.com/OpenRSI-Foundation/physics-commons/issues/104#issuecomment-7375595721) · [Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-651)
