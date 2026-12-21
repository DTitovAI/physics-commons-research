# From projected patches to one tensor on all sufficiently large square tori

## 1. A quantitative partial answer to PC-12187

Let $\psi_L$ be the unique normalized ground state on the side-$L$ square torus of a fixed translation-invariant finite-range interaction of bounded strength with fixed site dimension $q$ and a uniform gap $\Delta>0$. Fix a nonempty finite patch $R$ and let $\rho_L$ denote its marginal. All norms on states below are trace norms, without a factor of one half. We can take $q\ge2$ since $q=1$ is trivial. A PEPS uses the original physical sites with four virtual legs, contracted periodically. Tensors need not be injective.

**Theorem.**

1. For every accumulation point $\rho_*$ of $\rho_L$ and every $\epsilon>0$ there is a **single** repeated tensor whose normalized pure PEPS is defined and nonzero for every sufficiently large $L$. Its $R$-marginal converges to a state $\sigma$ with $\|\sigma-\rho_*\|_1\le\epsilon$. A bond bound is $\exp(O_R(\epsilon^{-2}))$ for fixed interaction and gap. Thus existence as asked holds whenever the specified local limit exists. This part uses no external PEPS approximation theorem.
2. For on-site and nearest-neighbour interactions, using Theorem 1.1 of the [open-square PEPS preprint](https://github.com/openai/math/tree/main/preprints/Polynomial-PEPS-approximation-of-gapped-square-grid-ground-states-September-24-2026), for each sufficiently large integer $m$ the construction gives
$$
 \|\sigma_m-\rho_{2m}\|_1\le C_R/m,\qquad
 \text{bond dimension}\le C m^c. \tag{1}
$$
This comparison to an even finite torus requires **no convergence hypothesis**. If $\rho_L\to\rho_*$ and $\|\rho_{2m}-\rho_*\|_1\le C m^{-\alpha}$ for some $\alpha>0$, it answers both questions affirmatively with polynomial bond in $1/\epsilon$. The constants may depend on the rate.
3. In particular, both answers hold for nearest-neighbour interactions stable in a finite set of translated field directions as in Section 5. A regularity condition on the limiting energy alone also suffices.

This does not assert local convergence or a power rate from the unperturbed gap. The large-torus tensor has no $L$-dependent boundary, seam, coefficients or extra physical levels.

## 2. Selecting one pure square

Translate $R$ into a fixed square with coordinate minima zero. In a torus of side $N\ge 2m$ designate an $m\times m$ square $B$. For a Hermitian test $O$ of norm at most one on $R$, let $S$ be the sum of its translates over the $h$ anchors with translated $R$ contained in $B$ without wrap. We have $h=m^2-O_R(m)$. Translation invariance of the ground density follows from uniqueness. With $a_O=\operatorname{Tr}O\rho_N$, the gap gives
$$
 \Delta\|(S-ha_O)\psi_N\|^2
 \le \langle S(H-E_0)S\rangle
 =\tfrac12\langle[S,[H,S]]\rangle \le C_R h. \tag{2}
$$
For each summand of $S$ only boundedly many Hamiltonian terms overlap it, and then only boundedly many second translates can contribute. This explains the last bound.

Let $\phi$ be any normalized vector on the torus with $\|\phi-\psi_N\|\le\eta$ after a phase choice. Then
$$
 \|(S/h-a_O)\phi\|\le C_R/m +2\eta .
$$
Use a fixed finite Hermitian basis of tests of norm at most one. Project the exterior of $B$ in a product basis. The probability-weighted squared residuals of the normalized conditional kets on $B$ sum to the original squared residuals, since the tests act only in $B$. Thus a single positive-probability outcome has the **sum over the basis** of squared residuals at most $C_R(m^{-1}+\eta)^2$. Denote its normalized pure ket by $v$. Cauchy-Schwarz for each expectation and finite-dimensional norm equivalence show
$$
 \left\|h^{-1}\sum_{x:\ x+R\subset B}\rho_{v,x+R}-\rho_N\right\|_1
 \le C_R (m^{-1}+\eta). \tag{3}
$$
Marginals are identified by translation. No lower bound on the selected probability is used. One must do the selection **on the approximant** to avoid dividing a vector error by a small outcome amplitude.

For part 1 take $\phi=\psi_N$ with $N$ sufficiently far along a subsequence approaching $\rho_*$. Any $v$ has an open-square PEPS representation with bond at most $q^{m^2}$ by consecutive Schmidt decompositions along a snake of nearest-neighbour sites. This bound is independent of $N$.

## 3. A polynomial-cost square for nearest neighbours

Take $N=2m$. Fold each coordinate $i\in\{0,\ldots,2m-1\}$ to $\min(i,2m-1-i)$. Every fibre in the resulting open square contains four spins. Neighbours on the torus map either to one site or to adjacent sites. The relabelled Hamiltonian has dimension $q^4$, bounded on-site and nearest-neighbour terms (group a bounded number per edge or site), unchanged unique ground vector up to regrouping, and the same gap.

Use [OpenAI, Polynomial PEPS approximation of gapped square-grid ground states, Theorem 1.1](https://raw.githubusercontent.com/openai/math/main/preprints/Polynomial-PEPS-approximation-of-gapped-square-grid-ground-states-September-24-2026/paper.pdf) on this open square. It supplies $\phi$ with polynomial bond in $m$ and $\eta\le1/m$. This is a mathematical input from the cited preprint. It is not a claim of efficient computation. Keep the sheet with both original coordinates below $m$. The exterior projections in Section 2 contract three physical spins **at each folded tensor**, leaving one original spin and all existing virtual legs. Consequently the selected $v$ has polynomial open-square bond. No unfolding of long virtual links onto the physical torus is necessary. Arbitrary finite-range plaquette interactions need not fold to nearest-neighbour terms, so this application is restricted as stated.

## 4. One repeated tensor, with no divisibility restriction

We give a general construction from any normalized open-square ket $v$ of side $m$ and bond $D_v$. Put $b=m+1\ge3$. In each periodic coordinate choose marker positions with successive spacings $b$ or $b+1$. A grid is a pair $(U,V)$ of such sets for the two coordinates. At sites with $x\in U$ only use $|0\rangle$, at $y\in V$ only use $|1\rangle$, and at a crossing use $|+\rangle=(|0\rangle+|1\rangle)/\sqrt2$. Use the first $m$ nonmarker coordinates after each marker in each axis as the payload. Each Cartesian product of two payload intervals carries its own copy of $v$. Any unused site is filled with $|0\rangle$. This specifies a normalized product of patches and flags $w_{U,V}$.

Take the coherent sum of these vectors with weights
$$
 \exp[-L(k_U+k_V)],\qquad k_U=L-b|U|,\quad k_V=L-b|V|, \tag{4}
$$
where $k$ counts long spacings. There is a literal finite local rule for this sum. In each axis a counter runs $0,1,\ldots,m$, followed by either zero or $m+1$ and then zero. At a site the horizontal coordinate is copied in the vertical direction and the vertical one in the horizontal direction. More explicitly each bond stores the ordered pair of endpoint counter pairs in the positive lattice direction, together with a payload index of dimension $D_v$ padded as necessary. The vertex enforces agreement of all copies of its own pair, transverse equality and the allowed forward transitions. For counter values both in $1,\ldots,m$, use that position's tensor of $v$. On an edge not internal to the same payload require virtual index one, including on the open boundary legs. Other vertices output the prescribed flags or filler. Multiply by $e^{-1}$ for **each** counter equal to $m+1$ at that site. Each extra line contributes $L$ such factors, giving (4). The counter range has $b+1$ values. The bond is at most $(b+1)^4 D_v$. A grid specifies exactly one global counter assignment, since each zero resets the counter. This is one tensor independent of $L$.

**Which sectors survive.** Put $n=\lfloor L/b\rfloor$ and $r=L-bn<b$. For all large $L$, $r\le n$. In each direction the maximal marker count $n$ is attained with $r$ long spacings. Every smaller count costs at least $b$ extra long spacings. After factoring out the common maximal-count weight, the norm of the entire discarded vector is at most $4^L e^{-bL}\to0$. The number $p_L$ of remaining grids is bounded by $(L\binom nr)^2$, polynomial in $L$ at fixed $m$.

**Coherence test.** For two distinct surviving grids put $a=|U\setminus U'|$ and $d'=|V\setminus V'|$. If $a>0$ and $d'\le n/2$, at least $n/2$ sites in $(U\setminus U')\times(V\cap V')$ compare $|+\rangle$ with $|1\rangle$. If $d'>0$ and $a\le n/2$, interchange axes and compare $|+\rangle$ with $|0\rangle$. In the remaining case both differences exceed $n/2$ and $(U\setminus U')\times(V'\setminus V)$ gives orthogonal flags. All are product sites in both states. After deleting any fixed test support $R$, the cross reduction therefore has trace norm at most $2^{-(n/2-|R|)/2}$ for large $L$, by contracting the common product sites and using trace-norm duality on the rest. This also controls the scalar overlaps. Thus the unweighted surviving sum has norm squared $p_L(1+o(1))$, is nonzero, and its normalized marginal differs by $o(1)$ from the uniform diagonal mixture. The discarded vectors do not affect either conclusion.

**Limit of the mixture.** The mixture is translation invariant. Compute its marginal by averaging translates separately in each grid. Only $O_{m,R}(L)$ anchors are near a long spacing, since there are at most $2(b-1)$ such spacings altogether. Elsewhere each counter phase gives exactly the marginal of the corresponding infinite regular grid of period $b$, with independent payloads on distinct squares. Each of the $b^2$ regular phases occurs $n^2$ times before deleting exceptional anchors, since each regular counter value occurs once per interval. Consequently the limit is precisely the uniform phase average $\sigma_m$ of the regular grid, for the entire sequence of sizes. Among the phases $h$ are inside a single payload. Hence
$$
 \left\|\sigma_m-h^{-1}\sum_{x:\ x+R\subset B}\rho_{v,x+R}\right\|_1
 \le 2(1-h/b^2)=O_R(1/m). \tag{5}
$$
This proves (1) by (3). In part 1 take $m=O_R(1/\epsilon)$ sufficiently large and choose $N\ge2m$ with $\|\rho_N-\rho_*\|_1\le\epsilon/2$. In part 2 a sufficiently large $m=O_R(\epsilon^{-\max(1,1/\alpha)})$ suffices under the rate assumption. When $\rho_L\to\rho_*$ the distance itself converges by the reverse triangle inequality.

## 5. Sufficient conditions stated in terms of the interaction

For each member $O$ of the fixed test basis let $e_L(s)$ be the ground energy per site after adding $s\sum_x O_x$ over the entire torus. Its thermodynamic limit $e(s)$ exists and
$$
 |e_L(s)-e(s)|\le C_R/L \quad (|s|\le s_0). \tag{6}
$$
Indeed compare a torus of side a common multiple of two large sizes with decoupled tori of each size in turn. The changed interaction norm divided by volume is bounded by a constant times the inverse tile side, counting terms near seams including periodic seams. The variational principle gives a uniform Cauchy estimate and then (6).

Suppose $e(s)=e(0)+a s+O(|s|^{1+\gamma})$ near zero for some $\gamma>0$ in each direction. Concavity brackets $e_L'(0)=\operatorname{Tr}(O\rho_L)$ by the slopes to $\pm s$. By (6) the difference from $a$ is at most $C_R(s^\gamma+1/(Ls))$. Taking $s=L^{-1/(1+\gamma)}$ gives a power rate for the whole fixed marginal. Differentiability alone suffices for convergence by taking the limits in order.

For example suppose that in each field direction the unique ground state and a uniform positive gap persist on a size-independent interval about zero. Here the field terms themselves may have the finite support $R$. With $F=\sum_x O_x$, perturbation theory gives
$$
 |e_L''(s)|=2L^{-2}\sum_{j>0}
 \frac{|\langle j|F|0\rangle|^2}{E_j-E_0}
 \le 2L^{-2}\operatorname{Var}_0(F)/\Delta'.
$$
This follows by differentiating the normalized eigenvector equation in the excited subspace. The double commutator bound (2) for the perturbed system gives an $O_R(1)$ bound uniformly in $L,s$. Take a subsequential limit of the bounded slopes at zero in the Taylor inequality using (6). It gives the required quadratic remainder for $e$ and fixes its unique slope. Here $\gamma=1$, so the local error is $O_R(L^{-1/2})$. Only the **unperturbed** nearest-neighbour Hamiltonian is used in Section 3.

The extra conditions in this section are sufficient tests. In particular (2) at zero bounds fluctuations within one torus, and does not by itself compare the means of different tori.
