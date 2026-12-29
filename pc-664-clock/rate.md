# Edge rate and its sharpness

Denis Titov · Quantitative version of [Theorem 1](proof.md)

Fix $0<q<2$ and either sign. Let $x=Q/L$, let $m$ be fixed and let $\omega$ denote the local limit in (2). For each exact unit energy eigenvector in the sector with $|E/L-e_\pm(q)|\le\delta$,
$$
 \|\rho_{B_0}-\omega\|_1
 \le C_{m,q}\left(L^{-1}+\sqrt{\delta+|x-q|}\right).
\tag{R1}
$$
Consequently the error relative to the pooled sector shell average is bounded by twice the right-hand side for every local contraction. The exponent $1/2$ on the width cannot be increased in general, even at fixed $x=q$.

**Distance from the optimizer.** Write $B=\delta+|x-q|+L^{-2}$ and let $\sigma=1$ on the lower edge and $-1$ on the upper. Use
$$
 g(r)=q-r-\sigma f(r),\qquad
 c_j=\sigma\cos(p_j+\beta),\qquad r=k/L .
$$
Every eigenvector has sharp $w,k,Z$ by §4. Work at a single twist of nonzero norm and normalize that component. Its mode occupations $n_j$ have sum $k$. Put $C=\sum c_j n_j$ and let $C_*$ be the sum of the $k$ largest $c_j$. An arc centered to within $\pi/L$ of the optimum and the projection upper bound imply
$$
 2 C_*/L=f(r)+O(L^{-2}),\qquad
 \sigma(E/L-e_\pm(q))
 =\sigma(x-q)+\sigma(g(r)-g(r_\pm))+2(C_*-C)/L+O(L^{-2}).
\tag{R2}
$$
The identity also holds at $Z=0$ by taking a basis component. Project $r\in I_x$ to $I_q$ at distance at most $|x-q|$. Since $g$ is Lipschitz, the signed difference at $r$ is at least $-O(|x-q|)$. On $I_q$ it dominates a positive constant times the squared distance from $r_\pm$. Indeed the one-sided linear term is nonnegative at a constrained optimizer and $\sigma g''(r_\pm)=2\pi\sin(\pi r_\pm)>0$, with strict separation on compact sets away from it. Hence
$$
 |r-r_\pm|=O_q(\sqrt B),\qquad C_*-C=O_q(LB).
$$
It suffices to consider small $B$. Then $r$ is bounded away from 0 and 1, $|Z|$ is bounded below by a positive constant times $L$, and (10) applies.

**Occupation error.** Take the top $k$ modes, including the whole last tied group, giving a reference arc $F$ of $k$ or $k+1$ modes. Choose a real cutoff $a$ strictly between the last included and the best excluded cosine. Their gap is $O(1/L)$ by the mesh. The extra mode, if present, costs at most this gap in
$$
 \sum_j |c_j-a|\,|n_j-1_{j\in F}|
 =\sum_{j\in F}(c_j-a)-\sum_j(c_j-a)n_j
 \le C_*-C+O(1/L).
$$
The cutoff stays a fixed distance from $\pm1$ for small $B$. At most $O_q(L\epsilon+1)$ modes have $|c_j-a|\le\epsilon$. Taking $\epsilon=\sqrt B$ gives
$$
 d=L^{-1}\sum_j|n_j-1_{j\in F}|=O_q(\sqrt B).
$$

**Why a further square root is unnecessary.** Write the local polynomial of §6 in normal order relative to $F$. Each split site annihilator of particle or hole excitations has norm at most one and sends the normalized clock vector to a vector of norm at most $\sqrt d$. The mode covariance is diagonal, as in §6. Every term with both creation and annihilation factors is therefore bounded by $d$, using the outermost operators on the two sides.

For terms with only creators, expand in mode indices. Our clock vector is an eigenvector of
$$
 \sum_j(a-c_j)b_j^\dagger b_j,
$$
where $b_j$ are the fermion mode annihilators and the scalar $c_j$ is the cosine above. Indeed both particle number and the cosine sum are sharp. Each excitation creator raises this operator by $|a-c_j|>0$, including a hole creator inside $F$. Every nonempty monomial consisting only of creators has zero expectation. The same holds for its adjoint. This step uses exact energies, even though the eventual comparison is with a window average.

There are boundedly many terms and contractions at fixed $m$ before any expansion into modes, with bounded coefficients. The local difference from the reference determinant is thus $O_m(d)$. Replacing the arc covariance by its integral costs $O_m(L^{-1}+|r-r_\pm|)$ including the possible extra mode. Replacing $w/n$ by $q-r_\pm$ costs $O_q(L^{-1}+\sqrt B)$. Equation (10) now proves (R1), including superpositions between opposite twists.

**Lower example.** Set $Q=L$, $k$ nearest to $2L/3$, $w=L-k$, and take a window of half-width $1/L$ in energy density about $e_-(1)$. For every twist choose the nearest consecutive arcs to the two centers $-\beta\pm L^{-1/2}$. Their angular rounding errors are $O(L^{-1})$. Since $g'(2/3)=0$, their energy densities exceed the limiting lower edge by
$$
 \frac{f(2/3)}{2L}+O(L^{-3/2}).
$$
The leading coefficient is less than one. These two families lie in the same window, which has exponential rank by the twist count. Their currents in (12) are $\pm f(2/3)/\sqrt L+O(L^{-1})$. At least one therefore differs from the common shell average by at least $f(2/3)/\sqrt L-O(L^{-1})$. The bond current has norm at most one because its two off-diagonal blocks are a partial isometry and its adjoint between disjoint occupation spaces. This witnesses the exponent for a fixed observable in the problem's supremum.
