# Local returns of a marked path and a transient entropy estimate

Denis Titov · Independent researcher · [PC-90471](https://github.com/OpenRSI-Foundation/physics-commons/issues/3696)

Use the given normalized occupation diffusion with coefficient $\sqrt\gamma$, hopping $-J$ and natural logarithms. We allow any occupation basis state initially and any nonempty proper interval $A$ of the even ring. Both estimates are for the entropy on each trajectory, averaged afterwards.

**Result.** Define $s=\sqrt2$ and
$$
 M=\begin{pmatrix}
 1&1&s\\
 1+s/2&1+s&0\\
 1/2+s/3&(1+s)/2&0
 \end{pmatrix},\qquad z=2J\rho(M)/\gamma .
$$
Here $\rho$ denotes spectral radius and $7.13880<2\rho(M)<7.13882$. For $z<1$, the mean entropy is bounded uniformly in length and time, and the mean absolute one-body coherence decays exponentially. At **every** positive rate,
$$
 \mathbb E S_A(t)\le C_{J/\gamma}\big[1+\log^2(1+\min\{L,\gamma t\})\big].       \tag{1}
$$
Thus the all-rate estimate also controls time growth uniformly in volume. It does not give a late-time area law at arbitrary weak monitoring.

We build on [Qian and Yu, #4228, proof §§1–4](https://github.com/QingyunQian/OpenProblemHunter/blob/610963dbb28ee43cac2f3c23165feba5c4c56074/problems/PC-090471-monitored-fermions/proof.md). Their threshold is $4(1+\sqrt2)$ and their all-rate late-time asymptotic has an explicit leading coefficient. We retain their trajectory and corrected-current ideas. The changes are an integrated count with forced exclusions and a localized finite-time estimate using no translation symmetry or relaxation to equilibrium.

## 1. Input from the marked expansion

Here we spell out the input so the precise exclusions in the new count can be checked. Under reference independent Brownian observations $B_a$ evolve a ket by
$$
 d\phi=(-iH-\gamma\sum_a n_a/2)\phi\,dt+\sqrt\gamma\sum_a n_a\phi\,dB_a.
$$
The norm square is the stochastic exponential with bounded integrands $2\sqrt\gamma\langle n_a\rangle$ at finite volume. Tilting by it and normalizing yields the specified equation by the Itô rule. Thus $\mathbb E|P_{ij}|=\mathbb E_0|\langle\phi,c_j^\dagger c_i\phi\rangle|$ for the normalized one-body projector $P$. It is a projector since exterior multiplication of the propagated occupied orbitals solves the reference equation (same-site cross terms vanish by rank one and antisymmetry). Writing $D=P_{AA}$ and $T=P_{A A^c}$ gives $D(1-D)=TT^\dagger$ and $S_A=\operatorname{Tr} h(D)$ for binary entropy $h$. This follows by diagonalizing the occupied Gram matrix on $A$, which factors the Slater vector into orthogonal occupied modes split across the cut. In particular $S_A\le2\sum_{i\in A,j\notin A}|P_{ij}|$ by $h(x)\le2\sqrt{x(1-x)}$ and the nuclear norm triangle inequality.

For $i\ne j$, expand the ket and bra in hops with diagonal stochastic propagation kept exact. The initial bits agree. At a hop exactly one vertical leg at each endpoint has disagreeing bits, so connecting these two disagreement legs decomposes the disagreements into closed paths and one open path between the terminal sites. Vertical interiors of the open path on the same site cannot overlap. A specification is a spatial nearest-neighbor walk $x_0=i,\ldots,x_k=j$ and the hop times $s_1,\ldots,s_k$ in path order, with $s_0=s_{k+1}=t$. The signs of the disagreement are fixed from the first endpoint, changing at time reversals. Put $\ell_i=|s_{i+1}-s_i|$ for $0\le i\le k$. By the marked-path bound of Qian and Yu, Eq. (4), the expected absolute contribution density after summing all unmarked events is at most
$$
 J^k\, 2^a\exp[-(\gamma/2)\textstyle\sum_{i=0}^k\ell_i],                   \tag{2}
$$
where $a$ is the number of local maxima of the hop times along the path.

For completeness, the reference weight of a pair of occupation histories averaged over each site is the exponential of $-\gamma/2$ times its disagreement time. The two hop series are absolutely integrable at fixed length and time by ordered simplices (a bound is $\exp(2LJt)$). Between marked events the complement evolves by $X\mapsto KXK^\dagger$ with hops touching marked sites removed. Its expected trace norm is at most $\|X\|_1$ by singular value decomposition, Cauchy–Schwarz and $\mathbb E_0 K^\dagger K=I$. The marked factors are independent on that interval and supply the decay in (2). The wrap sign is fixed by the conserved particle parity. At a move, only matched bits at the entering site are allowed, so pinching on that bit and relabeling its diagonal blocks with phases costs one in trace norm. At chronological creation the two possible matched incoming configurations $01,10$ are pinched and their diagonal blocks added with phases, also costing one. Chronological annihilation inserts two matched diagonal blocks with phases, costing two. These are the two possible hopping copies at a turn. Each event also costs $J$. The final signed diagonal pairing has norm at most one. Iteration gives (2) including all orderings of the distinct hop times, without a factorial. Coincidences may be discarded as null sets.

## 2. Integrating the first spatial returns

Time starts down and ends up. Write $\tau_i=1$ if the time direction changes at hop $i$, zero otherwise. Then $\sum_{i=1}^k\tau_i=2a+1$, hence $2^a\le\prod_{i=1}^{k-1}s^{\tau_i}$. Set $b_i=1$ if the spatial step at hop $i+1$ reverses that at $i$ ($1\le i<k$). The first spatial direction and the $b_i$ determine the walk. Time directions up to segment $k-1$ are fixed by $\tau_1,\ldots,\tau_{k-1}$.

If $b_i=1$, segments $i-1$ and $i+1$ are at the same site. Disjointness forces
$$
 \ell_i\ \ge\ \tau_i\ell_{i-1}+\tau_{i+1}\ell_{i+1}.                     \tag{3}
$$
Indeed, use the orientation of segment $i$ for increasing time coordinates and translate its beginning to zero. The preceding segment reaches right of zero precisely on a turn, and the next extends left of $\ell_i$ precisely on a turn. Their interiors must miss. This necessary test retains only returns after two hops.

Discard the last decay factor and the last summand in (3) for $i=k-1$. Changing times to $\ell_0,\ldots,\ell_{k-1}$ has unit absolute Jacobian. Extend the allowed lengths to the positive orthant subject only to these tests. Extract $(2/\gamma)^k$ so the remaining integral is the probability of the tests under independent exponentials of equal rate.

View the indices $0,\ldots,k-1$ as a line with edges flagged by $\tau_i$. Select vertices with $b_i=1$ and set $b_0=0$. A flagged edge joining two selected vertices forces equality of lengths and has zero integral. Otherwise condition on all free lengths, then integrate the selected ones. Each free vertex with $m$ selected neighbors along flagged edges now has weight $1/(1+m)$, by the exponential Laplace transform. This is exact for the retained constraints.

Use the three states selected, free without a flagged selected left neighbor, free with such a neighbor. On passing to the next vertex multiply by the current vertex weight and by $s^{\tau_i}$ for the new edge. For a selected vertex there are transitions of weights $1,1,s$. From a free vertex with left count $m=0,1$ the weight to selected is $1/(1+m)+s/(2+m)$ and to uncharged free is $(1+s)/(1+m)$. This yields $M$. The initial row is $e=(0,1,0)$ and the terminal column is $b=(1,1,1/2)^T$.

For a fixed initial site, summing over both first directions and all endpoints at order $k$ costs at most
$$
             2 (2J/\gamma)^k e M^{k-1} b .
$$
Only $k$ at least the ring distance contributes for a given endpoint. For each direction word at most $k$ starting sites in $A$ can end outside it, since each prescribed directed step can exit this interval from just one initial site. Consequently, with $u=2J/\gamma$,
$$
 \mathbb E S_A\le 4u\,e(I-uM)^{-2}b\qquad (u\rho(M)<1).                  \tag{4}
$$
This uses the matrix series with coefficient $k$. Positivity of the Perron vector gives exponential decay by comparison of $b$ with that vector. The numerical bracket in the statement can be checked without eigenvalue software. For $r>1+s$, set $v_1=1$, $v_2=(1+s/2)/(r-1-s)$, $v_3=(1/2+s/3+(1+s)v_2/2)/r$. The last two rows of $Mv=rv$ hold exactly. The first-row residual changes from positive to negative for $2r$ at the stated endpoints. The accompanying rational test brackets $s$ and checks both signs.

## 3. Smooth charges at finite time

Use dimensionless time $\theta=\gamma t$ and put $r=J/\gamma$. Write $K=-r(R+R^*)$ for the rescaled one-body Hamiltonian with $R$ the cyclic shift. Fix a real smooth function of compact support in $(1/2,5/2)$ equal to one on $[1,2]$. Label sites from one end of $A$ by $1,\ldots,|A|$. For a dyadic scale $d\le |A|/2$ use a diagonal weight $w$ obtained from the function at $j/d$ multiplied by a smooth step at $(|A|+1-j)/d$ that vanishes below $1/2$ and equals one from $1$ onwards. Extend by zero outside. This is one on the sites in the first half (including a middle site) at distance in $[d,2d)$ from the complement. The same construction works for the final scale $d\le\lceil|A|/2\rceil$ and for the reflected half. Zero extension to the integer line followed by periodization gives the bounds
$$
 \|w\|_2\lesssim\sqrt d,\quad\|\nabla w\|_2\lesssim d^{-1/2},\quad
 \|\nabla^2 w\|_2\lesssim d^{-3/2}
$$
by first and second differences on $O(d)$ sites. Here these are sequence norms. A bounded number of translates suffices even for the largest interval.

Following the current correction in §4 of Qian and Yu, put
$$
 F=d\Gamma(w),\quad C=d\Gamma(i[K,w]),\quad Y=F+C,\qquad
 {\cal L}Y=B=d\Gamma(-[K,[K,w]]).
$$
Indeed the dissipator $-\tfrac12\sum_j[n_j,[n_j,\cdot]]$ kills the diagonal and acts by $-1$ on off-diagonal one-body entries. The double commutator contains only shifts by $0,\pm2$ times second differences. The one-body Hilbert–Schmidt norms for $C,B$ are therefore $O_r(d^{-1/2}),O_r(d^{-3/2})$ respectively. For a Slater projection $P$, the variance of a Hermitian one-body lift is $\operatorname{Tr}(P b(I-P)b)\le\|b\|_{\rm HS}^2$. Also each one-body commutator $[|j\rangle\langle j|, i[K,w]]$ has rank at most two, so its lift has operator norm at most $\sqrt2$ times its Hilbert–Schmidt norm (decompose into rank-one terms). Summing the squared norms over $j$ therefore costs $O_r(1/d)$, since each entry of the current is counted twice.

Write $V(Z)=\mathbb E\operatorname{Var}(Z)$ and $v=V(Y)$. From the normalized Itô equation,
$$
 v'=2\mathbb E\operatorname{Cov}_{\rm sym}(Y,B)
 +\sum_j\mathbb E\langle[n_j,Y]^\dagger[n_j,Y]\rangle
 -4\sum_j\mathbb E\operatorname{Cov}_{\rm sym}(Y,n_j)^2.
$$
The derivative is in $\theta$, and the covariance is centered and symmetrized with factor $1/2$. The last term is the quadratic variation of the conditional mean. Since $v\lesssim_r d$, the first two terms together cost at most $K_r/d$ by Cauchy–Schwarz and the preceding bounds. Project the last term onto the weight vector $w$. The projected mean covariance $\mathbb E\operatorname{Cov}_{\rm sym}(Y,F)$ is at least $v-\sqrt{v V(C)}\ge v-K'_r$. Thus
$$
 v'\le d^{-1}\big(K_r-c(v-K'_r)_+^2\big)
$$
for some $c>0$. Trivial empty shells can be omitted. Initially $V(F)=0$ and $v=O_r(1/d)$. A constant supersolution and integration after dropping dissipation give
$$
 V(F)\le 2v+2V(C)\lesssim_r \min\{1,(1+\theta)/d\}.               \tag{5}
$$

By the projection identity, $\operatorname{Var}(F)=\tfrac12\sum_{ij}|w_i-w_j|^2|P_{ij}|^2$. Hence (5) controls the expected sum of the diagonal entries $u_i=(TT^\dagger)_{ii}$ on each shell, because $w_i=1$ there and $w_j=0$ outside. The function $g(u)=h((1-\sqrt{1-4u})/2)$ is increasing and concave on $[0,1/4]$ by differentiation, and $g(u)\le u\log(1/u)+O(u)$. Diagonal Jensen gives $S_A\le\sum_i g(u_i)$. On at most $d$ sites per half-shell, Jensen over sites and records now bounds the expected contribution by
$$
 O_r\big(\eta_d[1+\log(d/\eta_d)]\big),\qquad
 \eta_d=\min\{1,(1+\theta)/d\}.
$$
For example pad to $d$ entries with zeros and use the upper bound on their sum capped at $d/4$. Summing over dyadic $d\le\min(L,1+\theta)$ costs $O_r(1+\log^2(\min(L,1+\theta)))$. The remaining geometric tail, present only if $L>1+\theta$, costs $O_r(1+\log(1+\theta))$. This proves (1).
