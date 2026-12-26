# A sharp obstruction at the Coulomb scale

[PC-7259](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7259) asks for a uniform estimate with a small coefficient on two bulk integrals. Its answer is **no**, for every admissible choice of the parameters. The obstruction occurs already at total mass one.

## 1. Statement and inputs

Use the grand-canonical constrained search in three dimensions, with $q\ge1$ spin states, kinetic energy $-\Delta$, and Coulomb repulsion. Write
$$
 D[n]=\tfrac12\iint\frac{n(x)n(y)}{|x-y|}\,dx\,dy,\qquad E[n]=F_{\rm GC}[n]-D[n],
 \qquad R[n]=E[n]-\int e_{\rm UEG}(n).
$$
Put $B_j[n]=\int n^{j/3}$, $G[n]=\int|\nabla\sqrt n|^2$ and $H[n]=\int|\nabla n^\theta|^p$. Let $-\kappa$ be the classical uniform electron gas energy per unit volume at density one. For any $p>3$, $0<\theta<1$ with $2\le p\theta\le 1+p/2$ we prove the following sharp statement.

* On the whole class in the question one has
$$
 |R[n]|\le \kappa B_4[n]+C_q\big(B_5[n]+G[n]\big). \tag{1}
$$
* Even if any finite multiple of $H[n]$ is added, no smaller coefficient of $B_4$ works with finite coefficients on the other terms. In fact there are smooth compactly supported densities of mass one for which
$$
 \frac{R[n]}{B_4[n]}\longrightarrow\kappa,\qquad
 \frac{B_5[n]+G[n]+H[n]}{B_4[n]}\longrightarrow0. \tag{2}
$$

We use the following established results of Lewin, Lieb and Seiringer.

1. [The Local Density Approximation in Density Functional Theory](https://arxiv.org/abs/1903.04046), Theorem 1, defines the smoothed-boundary energy density. Theorem 2, (8) and the discussion after it motivate the question. Equations (16), (17), (20) and the quasi-free upper trial in Section 3 give
$$
 G[n]-1.64 B_4[n]\ \le\ E[n]\ \le\ C_q(B_5[n]+G[n]). \tag{3}
$$
Indeed the left side uses Hoffmann–Ostenhof and Lieb–Oxford. On the right take the kinetic accuracy parameter equal to one and realize the one-body contraction in a gauge-invariant quasi-free state. Its direct term cancels and exchange is nonpositive.
2. [Statistical Mechanics of the Uniform Electron Gas](https://arxiv.org/abs/1705.10676), Theorem 5.1, (5.2)–(5.4), and [Universal Functionals in Density Functional Theory](https://arxiv.org/abs/1912.10424), Theorem 7, (26)–(28), give
$$
 \lim_{r\downarrow0}e_{\rm UEG}(r)/r^{4/3}=-\kappa,\qquad
 e_{\rm UEG}(r)\ge-\kappa r^{4/3},\qquad
 e_{\rm UEG}(r)\le C_q r^{5/3}. \tag{4}
$$
For the lower bound, the scaled energy per $r^{4/3}$ is increasing in the kinetic coefficient $r^{1/3}$. Equivalently, at density one take the infimum with kinetic coefficient $r^{1/3}$ and use positivity of the kinetic energy. Under this dilation a fixed smoothing length changes by a constant factor, allowed by Theorem 1. For clarity, if $f$ denotes the survey's energy with kinetic operator $-\Delta/2$, then $e_{\rm UEG}(r)=f(8r)/16$. Indeed $n(x)\mapsto 8n(2x)$ multiplies kinetic energy by four, pair and direct energies by two, and volume by $1/8$. This preserves the coefficient $-\kappa$ in (27). We use only $\kappa>1$ from the classical bounds there. None of the numerical approximations to $\kappa$ need be exact.

## 2. A global estimate

From (3) and the lower bound in (4), $R\le \kappa B_4+C_q(B_5+G)$. To control the other sign, fix $0<\delta<2\kappa-1.64$. For sufficiently small $r$, (4) gives $e_{\rm UEG}(r)\le(-\kappa+\delta)r^{4/3}$. Above that fixed cutoff $r^{4/3}$ is bounded by a constant times $r^{5/3}$. Hence on the entire half-line
$$
 e_{\rm UEG}(r)\le(-\kappa+\delta)r^{4/3}+C_{q,\delta}r^{5/3}.
$$
So $-R\le(1.64-\kappa+\delta)B_4+C_{q,\delta}B_5$. This proves (1), since the first coefficient is smaller than $\kappa$. The integrals are finite by $L^1$ and $\sqrt n\in H^1$.

## 3. Saturation with a single electron

For $\int n=1$ we have the **identity**
$$
 E[n]=G[n]-D[n]. \tag{5}
$$
Every feasible state pays at least $G$ in kinetic energy and has nonnegative pair energy. The orbital $\sqrt n$ in one spin state attains both bounds. The same formula holds for smaller mass by mixing a normalized orbital with the vacuum.

Let $f$ be the unit-integral multiple of $\exp(-1/(1-|x|^2))$ in the unit ball, zero outside. Every positive power is smooth. At integer $K\ge2$, take $K$ centers $z_j=j(K+2)e_1$ and put
$$
 g_K(x)=K^{-1}\sum_{j=1}^K f(x-z_j),\qquad
 n_K(x)=K^{-3}g_K(x/K).
$$
These densities have mass one. For $g_K$ the self part of $D$ is $D[f]/K$. Points in distinct supports are at least $K$ apart, so the entire cross part is at most $1/(2K)$. After the dilation, $D[n_K]\le (D[f]+1/2)K^{-2}$. Disjointness and change of variables give
$$
 B_4[n_K]=K^{-4/3}B_4[f],\quad B_5[n_K]=K^{-8/3}B_5[f],
 \quad G[n_K]=K^{-2}G[f],\quad H[n_K]=K^{4-p-4p\theta}H[f].
$$
For instance the amplitude of each bump is $K^{-4}$, its linear extent is $K$, and there are $K$ copies. The exponent in $H/B_4$ is $16/3-p-4p\theta<0$. Thus (5) gives $E[n_K]/B_4[n_K]\to0$. Since $\|n_K\|_\infty=K^{-4}\|f\|_\infty$, the small-density estimate in (4) is uniform on all nonzero values of $n_K$. Its integrated error is $o(B_4[n_K])$. This proves (2).

Fix, for example, $\varepsilon=1/2$ before sending $K$ to infinity. Dividing the proposed bound by $B_4$ would give $\kappa\le1/2$. Even arbitrary finite gradient coefficients at that fixed accuracy would give the same contradiction. Thus no choice of the two inverse powers works.

## 4. Which gradient corrections escape this test?

A separate dilation shows that finitely many added terms $\int|\nabla n^r|^s$, $r>0$, $1\le s<\infty$, all with $s(1+3r)>4$, cannot repair the small bulk coefficient. First choose a **fixed** $K$ with $D[g_K]/B_4[g_K]<\kappa/4$, possible by the estimates above. For $n(x)=L^{-3}g_K(x/L)$ the ratio of each added term to $B_4$ scales as $L^{4-s(1+3r)}$. The two original gradient ratios and $B_5/B_4$ also vanish. By (4)–(5) the limit of $R/B_4$ is $\kappa-D[g_K]/B_4[g_K]>3\kappa/4$. This still contradicts $\varepsilon=1/2$.

The term $\int|\nabla n^{1/3}|^2$ suggested in the source is exactly on the boundary $s(1+3r)=4$. This argument leaves its sufficiency open. It is also consistent with (8), whose linear bulk integral stays equal to one throughout the example.
