# From a ket residual to a local lifetime

Continue [the construction](clusters.md) with energies in units of $J$ and $\eta=\epsilon/J$. The issue is that (8) controls coefficients per site while the error in a global vector can grow with the sample size. We first implement the change of state by a unitary and then repair only a single column of the transformed Hamiltonian.

## 1. A uniformly gapped path of auxiliary Hamiltonians

For $0\le s\le1$ and $n_i=|1\rangle_i\langle1|$, let
$$
 Q_i(s)=\exp(sA)n_i\exp(-sA)=n_i-s\sum_{S\ni i}a_S c_S,\qquad
 G(s)=\sum_i Q_i(s)^* Q_i(s).
$$
The $Q_i$ commute and are idempotents. Their joint kernel is the line spanned by $\exp(sA)\Omega$. Thus $G(s)$ is positive and has a unique ground vector. The interaction of $G(s)-G(0)$ and of $\dot G(s)$ has exponentially decaying local norm $O(\eta)$. Indeed each linear term is charged at most $|S|$ times. Products involve two sets $S,T$ meeting at $i$ and have connected envelope of size at most $\ell(S)+\ell(T)$. When rooted at $x\in S$, sum over $i\in S$ then over $T\ni i$, and also use the reverse rooting. All fixed powers of the sizes are absorbed by reducing the exponent in (8)'s input bound $\|a\|_\lambda\le M\eta$. Here the support of a term can be its actual set of sites, possibly disconnected. Its diameter is bounded by its envelope size.

For $i\ne j$ set $u_{ij}=\|[Q_i,Q_j^*]\|$ and $u_{ii}=0$. This nonnegative symmetric matrix has row sums $O(\eta)$. For linear terms use $2\sum_{S\ni i}|S||a_S|$ per orientation. For quadratic terms use
$$
 2\sum_{S\ni i}|a_S|\sum_{k\in S}\sum_{T\ni k}|T||a_T|.
$$
For any vector $v$ write $v_i=Q_i v$. Since $Q_i v_i=v_i$, Cauchy–Schwarz gives $\|Q_i^*v_i\|\ge\|v_i\|$. In the quadratic form of $G(s)^2$ this handles the diagonal. In an off-diagonal term commute $Q_i$ through $Q_j^*$:
$$
 \langle v,Q_i^* Q_i Q_j^* Q_j v\rangle
 = \|Q_i Q_j v\|^2+\langle v_i,[Q_i,Q_j^*]v_j\rangle .
$$
The norm square uses $Q_i Q_j=Q_j Q_i$ and likewise for their adjoints. Using $2ab\le a^2+b^2$ gives
$$
 G(s)^2\ge(1-\sup_i\sum_j u_{ij})G(s)\ge G(s)/2
$$
for small $\eta$. This estimates the gap of an auxiliary path only. No gap for $H$ above the false vacuum is assumed.

## 2. Locality of the dressing

Use the spectral flow of [Bachmann, Michalakis, Nachtergaele and Sims](https://arxiv.org/abs/1102.0842), or [Nachtergaele, Sims and Young, Theorems 6.3–6.4](https://arxiv.org/abs/1810.02428). The spin dimension and the range and norm bounds above are uniform, and balls have size $\le C(1+r)^d$ also on the tori. The smooth path has gap at least $1/2$ and a derivative of exponentially decaying strength $O(\eta)$ including any fixed size factor. There is a unitary $U$ transporting $\Omega$ to $\psi$ up to phase with a generator of strength $O(\eta)$ with all polynomial moments.

Here are the locality consequences in detail. The spectral-flow generator is a time integral of $\dot G(s)$ evolved by $G(s)$ against a gap filter with all absolute moments. For a derivative term on $X$, localize to its $r$-neighborhood by normalized partial trace outside. For times shorter than $r/(2v)$ a Lieb–Robinson bound gives error $\le C|X|\|\dot G_X\|\exp(-c r)$ after reducing the exponent, and for longer times use $2\|\dot G_X\|$ times the filter tail. Taking differences of successive localizations and summing at any given site loses only fixed powers of $r$ and $|X|$. This gives the stated generator bound and also applies on the periodic finite systems. All constants use the auxiliary gap, independent of $K$.

The Lieb–Robinson bound for this generator on the unit path interval implies the following for either conjugation by $U$. A term $B_X$ becomes a sum on $r$-neighborhoods $X^{(r)}$, $r\ge0$, with norms bounded for every fixed $p$ by
$$
 C_p |X|\|B_X\|(1+r)^{-p}.
$$
Use the same partial traces and differences, now with a polynomial Lieb–Robinson function with sufficiently many powers. The zeroth piece has norm at most $\|B_X\|$. Also $\|U^* O U-O\|\le C\eta |\mathrm{supp}(O)|\|O\|$ by integrating the commutator of the generator with the fixed probe. More generally a sum with rooted norm bounded by $u$ including all fixed size and diameter moments becomes one with the same kind of bounds $C_p u$ after conjugation. At a root $i\in X^{(r)}$ one may charge the original term to some point of $X$ in the radius-$r$ ball about $i$. The neighborhood size and diameter cost only polynomial factors. These estimates use constants for each fixed moment, not a claim that exponential decay is preserved.

## 3. Hermitian replacement and drift

Write $U^* R U=\sum_X B_X$ using Section 2. Equation (8) bounds the rooted norms with size and diameter moments by $C_p u$, where $u=\eta\exp(-\lambda K/2)$, using a little of the remaining weight. On the finite tensor factor of $X$ define
$$
 w_X=(I-|\Omega_X\rangle\langle\Omega_X|)B_X\Omega_X,\qquad
 D_X=|w_X\rangle\langle\Omega_X|+|\Omega_X\rangle\langle w_X|.
$$
Then $\|D_X\|=\|w_X\|\le\|B_X\|$, $D_X$ is Hermitian, and $D_X\Omega=(B_X-\langle B_X\rangle_\Omega)\Omega$. Consequently
$$
 F=U(\sum_X D_X)U^*,\qquad
 (H-F)\psi=\langle\psi,H\psi\rangle\psi,\qquad
 \sup_i\sum_{X\ni i}\|F_X\|\le C u.                                \tag{9}
$$
The scalar is real by taking the expectation. The last bound uses Section 2 once more. There is no multiplication by $\|\exp(\pm A)\|$ and the small Hermitian remainder is an interaction, not a small global norm.

Let $O(t)$ be evolved by the actual finite-range $H$. Stationarity in (9) gives
$$
 \left|\partial_t\langle O(t)\rangle_\psi\right|
   =|\langle i[F,O(t)]\rangle_\psi|\le C_O u(1+|t|)^d .
$$
Indeed sum the trivial commutator bound for terms intersecting the radius-$v|t|+1$ neighborhood of the support of $O$. For exterior terms use the finite-range Lieb–Robinson estimate
$C_O\|F_X\|\sum_{x\in X}\exp[-a(\mathrm{dist}(x,\mathrm{supp}(O))-v|t|)]$
and sum first at each site. This uses locality of the **physical** evolution and only a rooted strength estimate on $F$. Integration, $K=\lfloor(\delta/\eta)^d\rfloor$ and restoration of $J$ give (2). The same conclusion with an additional uniform $O_O(\eta)$ error holds for a probe changed by $O_O(\eta)$ in operator norm.

For fixed small $\eta$, take the thermodynamic limit first. Along any sequence of tori with interactions converging on finite sets around the probe, compactness gives subsequential local state limits. The finite-range Lieb–Robinson bound approximates each evolved local observable in any fixed time interval by its evolution in a fixed large ball uniformly in the torus. Thus (2) passes to each such limit, including throughout the lifetime interval at that $\eta$. No uniqueness of the subsequential state or exchange of the two limits is needed.
