# A finite-block test for local equilibration with volume-independent observation time

Denis Titov · Independent researcher · [PC-1067](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1067)

## 1. A microscopic sufficient condition

The equilibrium value below is the infinite-time average **on the same finite lattice**. We give a static sufficient test, an exact variational characterization of its scope, an interacting spin-chain example and an obstruction. The test works for a fixed required precision. It need not succeed on every quench.

Use a translation-invariant, time-independent finite-range interaction of bounded strength on $\mathbb Z^d$, with finite-dimensional sites, and its periodic restrictions to side $L$. A fixed unit cell can be a site. Write $\delta X=i[H,X]$ with only terms touching the support of $X$. Fix a local Hermitian observable $A$. Specify finitely many local Hermitian densities $Q_j$ whose translation sums commute with the finite Hamiltonians for all large $L$, and target values $q_j$. This list may be empty. One can include the energy density. Impose translation invariance of the initial density matrix and $|\langle Q_j\rangle-q_j|\le e$ with $e>0$. These are conditions on a homogeneous preparation after a quench. They persist for all times.

For a finite cube $\Lambda_R=[-R,R]^d$ take the following compact set $\mathcal K_{R,e}$ of matrices:

* $\sigma\ge0$, $\operatorname{tr}\sigma=1$ on that cube.
* $m_X=\operatorname{tr}(\sigma X)$ is the same for any two translated copies of an operator whose supports both lie inside. It suffices to impose this on a tensor-product basis.
* $|m_{Q_j}-q_j|\le e$.

Use only cubes containing all the displayed supports. On real polynomials in moments of local Hermitian operators define $D m_X=m_{\delta X}$, with the product rule. Include the interaction padding for all differentiated operators **inside** the cube. All commutators are computed before restriction. There is no artificial open-boundary generator acting on a marginal.

**Test.** Exhibit $R,e$, a real scalar $a$ and a real polynomial $\Phi$ of degree at most two in these moments such that
$$
 (m_A-a)^2+D\Phi\le b\qquad\text{on }\mathcal K_{R,e}. \tag{1}
$$
Use $b\ge0$ and a nonempty set. A bound on $M=\max\Phi-\min\Phi$ suffices. For fixed dimensions these are finite polynomial inequalities in real coordinates; with real algebraic data even coefficient search with specified slack is a real closed field problem. This need not be computationally cheap. Neither a time trajectory nor an unknown diagonal ensemble enters the test.

**Guarantee.** Let $f_L(t)=\operatorname{tr}(\rho_L A(t))$, $\bar f_L=\lim_{T\to\infty}T^{-1}\int_0^T f_L(t)\,dt$. This limit exists in finite dimension, including degeneracies. On every torus large enough to embed the padded cube without wraparound, and every start $s\ge0$, one has
$$
 \frac1T\int_s^{s+T}|f_L(t)-\bar f_L|^2\,dt
 \le 4b+2M/T. \tag{2}
$$
In particular for tolerance $\xi>0$ and exceptional fraction $0<p<1$, choose $4b<p\xi^2$ and
$$
 T\ge T_*=\frac{2M}{p\xi^2-4b},\qquad T>0 .
$$
The fraction of times with error exceeding $\xi$ is at most $p$. For example if the interaction range is $r$, $L>2R+2r+2$ suffices when all translation sums are conserved there. The bound has no volume or starting-time factor. It applies to the first observation window and also to windows containing late recurrences. It gives no last exceptional instant.

**Proof.** The actual marginal always belongs to the test set. The ordinary derivative of $\Phi$ along the finite dynamics equals $D\Phi$. Integrating (1) bounds the mean square about $a$ by $b+M/T$. Jensen's inequality on windows starting at zero, then $T\to\infty$ at fixed $L$, gives $|\bar f_L-a|^2\le b$. Use $|x+y|^2\le2|x|^2+2|y|^2$ and then Markov's inequality. This proves (2). If a bounded interval of several conserved means is to be covered, finitely many overlapping tests with different centers may be used, taking the largest required cube and time. The conserved values select the applicable test once.

## 2. How restrictive is the test?

Here is an exact statement. Let $K$ be the nonempty compact space of translation-invariant infinite-lattice states with the specified **exact** density expectations $q$. Use the topology of convergence on local observables. Such states are equivalently consistent positive normalized local marginals on all finite regions. The time evolution acts continuously on $K$, by the finite-range construction detailed below. For fixed $a$ write $F=(m_A-a)^2$. Then
$$
 \begin{split}
 \inf_{R,e>0,\Phi}\ \max_{\sigma\in\mathcal K_{R,e}}(F+D\Phi)
 &=\max_{\mu\ {\rm invariant\ probability\ on}\ K}\int_K F\,d\mu\\
 &=\lim_{e\downarrow0}\limsup_{T\to\infty}\limsup_{L\to\infty}
 \ \sup_{\rho_L}\ \frac1T\int_0^T(f_L(t)-a)^2\,dt. \tag{3}
 \end{split}
$$
The infimum uses integer cubes, positive margins and only polynomials of degree at most two. The last supremum is over all homogeneous initial states with the indicated density tolerance $e$ on that torus. An arbitrary start is equivalent by invariance of this class. The middle expression is an average of **squared expectations**, not an expectation of an operator square. In particular a stationary mean alone does not rule out an invariant probability supported on an oscillating orbit.

**Local approximation used in the proof.** For a local $X$, the finite evolution of $X$ and its time derivative, uniformly on any fixed compact interval, can be approximated in operator norm as accurately as desired by padded local operators and their commutators, uniformly on all sufficiently large tori. Here are details to justify this particular use of locality. Let $J$ bound the sum of term norms incident on a site, $m\ge1$ bound the number of sites in one term, and $k$ be the initial support size. The $n$-fold commutator obeys
$$
 \|\delta^n X\|\le \|X\|(2J)^n\prod_{\ell=0}^{n-1}(k+m\ell).
$$
Expand by ordered term lists. Each nonzero step must meet the accumulated support, whose size increases by at most $m$ per step **along that list**. The Taylor series and its differentiated series converge uniformly for $2Jm|t|<1$. Every fixed truncation fits in a common cube. Iterate finitely many such small steps, truncating on each local approximant. The norm $\|X\|+\|\delta X\|$ is preserved by the exact finite evolution, so errors sum. For uniformity over the final partial step the same convergence radius works for every fixed previous truncation. This construction defines the infinite dynamics on local limits by norm approximation, preserves products and positivity, and gives the group law by the same error bound. Negative times work identically. For a homogeneous infinite state, periodize its restriction to a box by using that density matrix on the torus and averaging over lattice translations. For each fixed support the fraction crossing a seam goes to zero, so these approximants converge locally. Evolving for fixed times preserves this convergence by the approximation just proved. Conservation of the means therefore passes to infinite homogeneous states and $K$ is invariant.

**Proof of (3).** Let $B$ denote the middle maximum. Compactness and continuity give existence: invariant measures form a closed set and subsequential limits of empirical measures over diverging times are invariant by a time-shift endpoint bound. Integrating $D\Phi$ against any invariant probability gives zero by differentiation, so the left side is at least $B$.

Conversely for any $\eta>0$ there is a fixed $T$ with
$\sup_{\rho\in K} T^{-1}\int_0^T F(\rho_t)dt\le B+\eta$.
Otherwise empirical measures of offending trajectories with $T\to\infty$ have an invariant limit contradicting maximality. Define on $K$
$$
 \Psi(\rho)=\int_0^T(1-t/T) F(\rho_t)\,dt .
$$
Differentiating along the orbit and integrating by parts gives $F+D\Psi=T^{-1}\int_0^T F(\rho_t)dt$. Approximate the integral and its derivative by Riemann sums and replace the finitely many $A(t)$ by local Hermitian approximants in the preceding norm. The products of moments and their derivatives converge uniformly by boundedness. This yields a quadratic local polynomial $\Phi$ with $F+D\Phi\le B+2\eta$ on $K$. For this **fixed** polynomial the bound with $3\eta$ holds on some finite $\mathcal K_{R,e}$. Otherwise take violating marginals on increasing cubes with margins decreasing to zero. A diagonal subsequence gives consistent positive marginals defining a homogeneous state in $K$, a contradiction on the fixed support. This proves the first equality. No assumption that each candidate marginal extends to an infinite state was made.

For the second equality every finite witness bounds the nested limits from above by integration as in §1. For the reverse inequality and any fixed $T$, there is a state in $K$ with its time average of $F$ at least $B$, by averaging first over a maximizing invariant measure. Its translation-averaged finite restrictions approximate that window and satisfy any fixed positive margin for all sufficiently large $L$. This proves the lower bound in precisely the limit order stated.

## 3. A class with a converse for the actual temporal mean

Suppose every stationary homogeneous state in $K$ agrees on $m_A=a$. This is a static uniqueness condition on **one expectation**. In the limit it can also be tested by the range of $m_A$ on increasing blocks with $m_{\delta X}=0$ for every padded local basis element, shrinking the charge margin. Indeed compactness gives the limiting constraints, and vanishing on local derivatives implies stationarity by the graph-norm approximation of §2. The maximum and minimum converge by the same compactness argument.

Under this condition (1) with arbitrarily small $b$ is **equivalent** to uniform most-time equilibration to each finite system's own mean at all precisions in the following sense: for each $\xi,p>0$ there are $e>0,L_0,T_0$ such that the fraction bound holds for every admissible homogeneous state at this margin, $L\ge L_0$, every start and $T\ge T_0$. Sufficiency is (2). For necessity the temporal density matrices of the finite systems (their infinite-time Cesàro states) are stationary. For shrinking margins and growing sizes every local cluster limit belongs to $K$ and is stationary by §2. Thus $|\bar f_L-a|$ becomes uniformly small upon choosing the margin small and the size large, by contradiction with a sequence of exceptions. The most-time property gives mean square at most $\xi^2+4\|A\|^2p$ about $\bar f_L$. The last side of (3) must be zero, proving necessity.

Without stationary uniqueness the test remains sufficient. A conserved observable with different allowed values is a simple reason why a single common center need not be necessary. We do not infer a necessary condition for an individual preparation from a worst-case bound on a class.
## 4. An explicit interacting family and a witness

The following sufficient subcriterion makes (1) constructive. Suppose there are local, possibly complex, moments $z_j$, $j\in\mathbb Z$, with
$$
 \sum_{|j|\le R+1}|z_j|^2\le1,\qquad
 Dz_j=-i(\Omega z_j+z_{j-1}+z_{j+1}),\qquad m_A=2\operatorname{Re}z_0 . \tag{5}
$$
The norm bound must hold for all marginals on a block containing the indicated strings, and the equation is required only through $|j|\le R$ on that block. Complex notation here abbreviates two real moments. We give an actual spin example below.

Fix $\tau\ge1$, let $h_R$ be the matrix in (5) on $[-R,R]$ with the two exterior terms dropped, and put $z=(z_{-R},\ldots,z_R)$. With $v_s=e^{ish_R}\mathbf e_0$, $P_s=v_s v_s^*$, use
$$
 \Phi=4 z^*\int_0^\tau(1-s/\tau)P_s\,ds\, z,\quad a=0,\quad
 B_R=\sum_{n\ge R}(2\tau)^n/n!.
$$
Then (1) holds with
$$
 b=72/\sqrt\tau+(16+4\tau)B_R,\qquad M\le2\tau. \tag{6}
$$

Here are details. Drop the common scalar phase from $v_s$. Its norm on the two boundary sites is at most $B_R$, since shorter walks cannot get there and the adjacency norm is at most 2. Extend the vector by zero to $\ell^2(\mathbb Z)$. Its difference from the full-line orbit has norm at most $2B_R$ by the same exponential series. Hence the corresponding rank-one projections differ by at most $4B_R$. Now $Dz=-ih_Rz-i r$, where $r$ is supported at the ends with entries $z_{\pm(R+1)}$ and has norm at most one ($R\ge1$). Differentiation of $z^*P_s z$ along the true generator gives $z^*(\partial_s P_s)z$ with an error at most $2B_R$ from $r$. Integration by parts therefore bounds $m_A^2+D\Phi$ by four times the norm of the time-averaged full-line projector plus $16B_R+4\tau B_R$. Also $0\le\Phi\le2\tau$.

For completeness, Fourier transformation sends the full-line adjacency to $2\cos k$. In the cyclic subspace of $\mathbf e_0$ its measure is $d\mu(x)=dx/(\pi\sqrt{4-x^2})$ on $(-2,2)$; the orthogonal complement does not enter. An interval of radius $r$ has mass at most $2\sqrt r$ by integrating separately on the two halves and using $4-x^2\ge2(2-|x|)$. The averaged kernel is bounded by $\min(1,2/(\tau|x-y|))$. For each $x$ split at $r=2/\tau$ and then use shells $2^j r<|x-y|\le2^{j+1}r$. The row and column integrals are at most
$$
 2\sqrt r+2\sqrt{2r}\sum_{j\ge0}2^{-j/2}\le18/\sqrt\tau.
$$
Cauchy–Schwarz with this kernel bound (the Schur test) gives (6). Taking $R=\lceil16\tau\rceil$ makes $B_R\le(2e_{\rm nat}\tau/R)^R/(1-2\tau/(R+1))$ exponentially small, where $e_{\rm nat}=\exp(1)$. First choose $\tau$ large enough for the desired $b$ and then apply (2). The witness uses only a finite matrix. With strict slack its coefficients can equally be replaced by rational approximations using norm bounds on (5).

**Spin realization.** Each cell has qubits $a_j,b_j$ and a link qubit with Pauli $U_j=Z^{\rm link}_j$. Use $\sigma^-=|0\rangle\langle1|$, $\sigma^+=(\sigma^-)^*$, $Z=1-2n$, $n=|1\rangle\langle1|$. For real $\Omega$ take the post-quench Hamiltonian
$$
 H=\sum_j\left[\Omega n_{b_j}+
       (U_j\sigma^+_{b_j}Z_{a_{j+1}}\sigma^-_{b_{j+1}}+
       {\rm h.c.})\right]+H_{\rm aux}.
$$
The optional homogeneous finite-range $H_{\rm aux}$ acts on links through the commuting $U_j$ and may involve other local spins arbitrarily. For example it can contain $U_j X^s_j X^s_{j+1}+Z^s_j+X^s_j$ on additional spins. Neither the $a,b$ spins nor operators changing $U_j$ occur in this term.

On any sufficiently large open patch order qubits $a_j,b_j,a_{j+1},b_{j+1},\ldots$ and put $c_\ell=(\prod_{k<\ell}Z_k)\sigma_\ell^-$ in this order, skipping links and extra spins. These satisfy the canonical anticommutation relations. Set $W_j$ to the product of $U$ on the path from cell 0 to $j$, $W_0=1$. Then put
$$
 O_j=c_{a_0}^\dagger W_j c_{b_j},\qquad
 z_j=m_{O_j},\qquad A=O_0+O_0^\dagger .
$$
The two left strings cancel outside the interval between the endpoints, so this defines genuinely local operators for every fixed $j$, independently of the patch origin. The hopping term is $U_j c_{b_j}^\dagger c_{b_{j+1}}$ plus its adjoint. As $W_{j+1}=W_j U_j$, the dressed annihilators $W_j c_{b_j}$ satisfy the same anticommutation relations and the hopping gives exactly (5) on every padded patch. Terms outside it commute with the even strings. For any unit vector of coefficients, a combination of these dressed annihilators has operator norm at most one by the anticommutation relations. Multiplying by $c_{a_0}^\dagger$ and taking expectations proves the norm bound by duality. This entire calculation is local. It invokes no choice of fermionic boundary condition for the torus.

In particular one may prepare the same $(|10\rangle+|01\rangle)/\sqrt2$ on each $a,b$ cell and all links up, with $H_{\rm aux}=0$. This homogeneous product across cells has $f(0)=1$, $z_0=1/2$, $z_j=0$ for $j\ne0$, and $f''(0)=-(\Omega^2+2)$ by (5) on a sufficiently large ring. The observable genuinely evolves. Equations (2) and (6) work for **all** homogeneous states of this model including correlated ones. The spin interactions have a special linearly evolving observable sector. The abstract criterion (1) needs no such sector.

## 5. An obstruction and relation to prior work

Consider instead $H=\sum_j\boldsymbol\sigma_j\cdot\boldsymbol\sigma_{j+1}+\frac{\omega}{2}\sum_j Z_j$ with $\omega\ne0$, and $A=X_0$. In every stationary homogeneous state $m_A=0$: the exchange conserves total $Y$ and the field rotates total $Y$ into total $X$. Equivalently on the infinite chain the two exchange commutators have canceling expectations by translation invariance. The homogeneous product of positive $X$ eigenstates, however, gives $f(t)=\cos(\omega t)$ since the exchange commutes with global rotation and acts as a scalar on this symmetric state. Its mean is zero but its mean-square deviation tends to $1/2$ at any size. Thus homogeneous preparations, finite range and uniqueness of the stationary expectation alone do not suffice. Invariant probabilities on the state space detect this obstruction.

[Wilming et al.](https://arxiv.org/abs/1704.06291) motivate the size question. Compare [Short and Farrelly](https://arxiv.org/abs/1110.5759) on finite-time bounds and [Ćwikliński](https://arxiv.org/abs/2610.16351) on temporal-state and local-correlation bounds with a maximally mixed bath. The auxiliary-function principle has a direct precedent in [Tobasco, Goluskin and Doering](https://arxiv.org/abs/1705.07096) for nonlinear dynamical systems. For the general locality background see [Nachtergaele and Sims](https://arxiv.org/abs/1004.2086). Our earlier [#269](https://github.com/OpenRSI-Foundation/physics-commons/issues/269) gave model-specific rates for the [two-colour exclusion ring](https://github.com/DTitovAI/physics-commons-research/blob/3f94fc53a91c2dcb72252521aef2c01f1e0cc7d2/pc-1067/proof.md). The proposed new part is a finite-block microscopic test across interactions, with quadratic degree sufficing for (3), its precise converse regime, and (6). This is an answer to the request for **conditions guaranteeing** size-independent onset. It is neither a universal claim of fast equilibration nor a classification of all individual quenches or proof of generic thermalization.
