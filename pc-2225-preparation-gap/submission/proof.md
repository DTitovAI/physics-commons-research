# From fixed-window equilibration to joint macroscopic concentration by a preparation gap and operator bandwidth

Denis Titov · Independent researcher · PC-2225

## 1. Statement

The question in [PC-2225](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2225) asks for verifiable sufficient conditions. We give a finite algebraic test and a class where it reduces to a local operator calculation. The test concerns the action of the physical Hamiltonian on a Hamiltonian specifying the preparation. It requires no lower bound on the physical spectral gap, no nonresonance assumption and no effective-dimension estimate.

Let $V$ denote volume, $H$ a finite lattice Hamiltonian as in the question, $\psi$ the pure energy-shell initial vector and $\rho_{\rm mc}$ the normalized shell projector. Use the Cesàro upper average $\mathcal A$ on $[0,T]$ as $T\to\infty$ at each fixed volume. Assume
$$
 m_V=\mathcal A d(t)=o(1),\qquad
 d(t)=\max_{\operatorname{diam}(B)\le\ell}
 \tfrac12\|\rho_B(t)-\rho_{{\rm mc},B}\|_1 ,
$$
where $\rho(t)$ is the state of $\psi_t=e^{-itH}\psi$. Consider a fixed finite list of commuting $A_j=S_j/v_j$ with $v_j\ge cV$ the region sizes. Each $S_j$ is a sum of $O(V)$ uniformly bounded Hermitian local terms with supports of diameter at most $\ell$. Section 4 allows larger supports. Write $a_j=\operatorname{tr}(\rho_{\rm mc} A_j)$. Fixed coarse graining means fixed nonzero tolerances around $a_j$ or bins with the means uniformly inside their boundaries.

**Preparation test.** Exhibit a positive Hamiltonian $K$ with a unique normalized zero-energy ground vector $\phi$, gap at least $\gamma>0$ and norm at most $L$. All these quantities may depend on $V$. Require $\eta=\sqrt{1-|\langle\phi,\psi\rangle|^2}=o(1)$. A fixed-depth preparation circuit applied to a product vector, for example, has the conjugated sum of local mismatch projectors as a possible $K$. Projecting the preparation into a shell of probability $1-o(1)$ is allowed.

**Operator test.** For each $j$, write $S_j=\sum_{c=1}^{q_j}S_{jc}$ with bounded $q_j$ and $\|S_{jc}\|=O(V)$. A single term $S_{j1}=S_j$ is permitted. For every layer $S=S_{jc}$ with spectral projectors $P_u$, require
$$
 P_u\,\operatorname{ad}_H^n(K)\,P_v=0
 \quad\text{if } |u-v|>w,\quad 0\le n< D_{\mathcal H}^2 ,
 \qquad \frac{Lw^2}{\gamma V^2}=o(1).                    \tag{1}
$$
Here $D_{\mathcal H}$ is the Hilbert dimension, $\operatorname{ad}_H X=[H,X]$ and $w$ is a common upper bound. The layers need not commute with one another. Condition (1) is finite but can be expensive. One can instead find an invariant linear space containing $K$ whose elements have bandwidth $w$ for every layer.

**Conclusion.** For the joint projective measurement let $p_t(\epsilon)$ be the probability that at least one outcome differs from $a_j$ by more than $\epsilon$. For every fixed $\epsilon>0$,
$$
 \mathcal A p_t(\epsilon)\le
 C\epsilon^{-2}\left(m_V+\eta+\frac{Lw^2}{\gamma V^2}\right)=o(1). \tag{2}
$$
Here and below $C$ is independent of $V,t,\epsilon$. Hence the exceptional times with failure probability above $\delta>0$ have upper density at most the right side divided by $\delta$. Even a tolerance and an exceptional probability tending sufficiently slowly to zero are possible. If a thermodynamic limit of the means exists it may be used as target by increasing the tolerance by $o(1)$.

## 2. Why the preparation controls macroscopic fluctuations

The finite test implies $K_t=e^{-itH}K e^{itH}$ is banded for every layer at every time. Indeed the commutator map acts in dimension $D_{\mathcal H}^2$, so Cayley–Hamilton and exponentiation give the assertion. The state $\phi_t$ is the unique ground vector of $K_t$ with the original gap.

We give the bandwidth estimate explicitly. If $P_u X P_v=0$ for $|u-v|>w$, then
$$
 \|[S,[S,X]]\|\le 9w^2\|X\|.                            \tag{3}
$$
For $w=0$ this is immediate. Otherwise group the spectrum of $S$ into half-open intervals $[bw,(b+1)w)$ indexed by integers $b$. Write $S=wB+R$, where $B$ equals $b+1/2$ on interval $b$ and $\|R\|\le w/2$. Only the main and first off-diagonals of the block matrix of $X$ can survive. Each separate off-diagonal has norm at most $\|X\|$ by orthogonality of its input and output blocks. Thus $\|[B,X]\|\le2\|X\|$, giving $\|[S,X]\|\le3w\|X\|$. The commutator has the same bandwidth, so iterate.

In the state $\phi_t$, the spectral gap and (3) give
$$
 \gamma\,\operatorname{Var}_{\phi_t}(S)
 \le \langle S K_t S\rangle_{\phi_t}
 =\tfrac12\langle [S,[K_t,S]]\rangle_{\phi_t}
 \le \tfrac92 L w^2.                                    \tag{4}
$$
This is a standard ground-state gap argument. Its use here rests on transporting the preparation and certifying bandwidth instead of assuming a gap for $H$. Take the triangle inequality for the vectors $(S_{jc}-\langle S_{jc}\rangle)\phi_t$ and divide by $v_j$. This bounds $\operatorname{Var}_{\phi_t}(A_j)$ uniformly by $9q_j^2 Lw^2/(2\gamma v_j^2)$. Trace distance of the pure states stays $\eta$ at all times. Comparing the first and second moments costs at most $6\eta\|A_j\|^2$ in variance.

By locality, $|\langle A_j\rangle_{\psi_t}-a_j|\le C d(t)$, whose square has average at most $C^2m_V$ because $d\le1$. Add this squared bias to the variance, use the spectral Chebyshev inequality about $a_j$, and sum the probabilities. Commutation of the totals makes this a bound on the joint measurement. Ordinary Markov inequality in time proves the last assertion of (2).

## 3. How to check (1) without following the dynamics

On bounded-coordination lattices with bounded support sizes and bounded overlap, color the local terms of a total by disjoint support, using a bounded number of colors from a greedy coloring. In a layer of disjoint terms of norm at most $J$, an operator on $r$ sites commutes with every summand except at most $r$ of them. In a joint eigenbasis of those disjoint terms its bandwidth is at most $2Jr$. The same holds for any linear combination of such operators, with no restriction on the number of coefficients or on the distance between sites. For fermion lattices take even local densities so disjoint operators commute with them.

Thus for an extensive parent of constant gap, confinement of its commutator orbit to the span of terms on $o(\sqrt V)$ sites suffices. For example, under a quadratic fermion Hamiltonian commutation acts linearly on the individual fermion fields. The product rule preserves the span of monomials of bounded degree. Arbitrary spatial spreading of their coefficients is allowed. A bounded-depth circuit of bounded-size local parity-preserving gates enlarges each support by at most a constant factor. Conjugating the Hamiltonian and preparation together by such a circuit therefore works also for multibody Hamiltonians unitarily related to quadratic ones. Spin observables under a nonlocal Jordan–Wigner map require a separate check. Section 5 gives one.

## 4. Two relaxations

**Equilibration of the means.** If a density is larger than the given window, a sufficient replacement test on each normalized $A_j$ is a representation on the shell, up to operator norm $\epsilon_V=o(1)$, by
$$
 a I+\sum_\nu b_\nu e^{is_\nu H}O_\nu e^{-is_\nu H},
 \qquad \sum_\nu |b_\nu|\|O_\nu\|=O(1),
$$
where the $O_\nu$ fit the window. Test this identity after compression by the shell projector on both sides. Neither state leaves the shell. Each fixed-volume time translate of $d$ has the same upper average, even for volume-dependent shifts. Thus the averaged absolute bias is at most $2\epsilon_V+2m_V\sum_\nu |b_\nu|\|O_\nu\|$. Boundedness converts this to a squared-bias estimate. This adds $O(\epsilon_V)$ inside the parentheses of (2).

**Small off-band terms.** For one layer let $\mathcal R X=\sum_{|u-v|>w}P_u X P_v$. Group equal energy differences before summing, using spectral projectors $\Pi_E$ of $H$,
$$
 K_\lambda=\sum_{E-E'=\lambda}\Pi_E K\Pi_{E'},\qquad
 b_*=\left(\sum_\lambda\|\mathcal R K_\lambda\|_{\rm HS}^2\right)^{1/2}.
$$
The Hilbert–Schmidt norm here is unnormalized. By time averaging the square, $\mathcal A\|\mathcal R K_t\|\le b_*$. Apply (3) to $K_t-\mathcal R K_t$ with norm at most $L+\|\mathcal R K_t\|$, and use $4\|S\|^2\|\mathcal R K_t\|$ for the remainder. Taking $w\le 2\max_{jc}\|S_{jc}\|$ without loss, the addition in (2) is $O(\max_{jc} b_*/\gamma)$ by the squared triangle inequality. Thus an $o(\gamma)$ residual suffices. No separation of distinct frequencies as $V$ grows enters this statement, since the infinite time average is taken first.
## 5. Example with microscopic equilibration proved and a nonequilibrium macroscopic observable

Take an open chain of $V=p-1$ spins, with $p$ tending to infinity over odd primes. Write $n_x$ for occupation, $Z_x=1-2n_x$ and $Z_0=Z_{V+1}=I$. Let
$$
 H_f=\sum_{x=1}^{V-1}(\sigma_x^+\sigma_{x+1}^-+\sigma_x^-\sigma_{x+1}^+),\qquad
 C=\prod_{x=1}^{V-1}(-1)^{n_x n_{x+1}},\qquad H=C H_f C^\dagger.
$$
Hopping on bond $x,x+1$ is now multiplied by $Z_{x-1} Z_{x+2}$. This follows by comparing the phases before and after exchange of unequal bits. It is a bounded short-range multispin Hamiltonian with a depth-two reduction to free dynamics.

Let $\phi$ have all even sites occupied and all odd sites empty. Take
$$
 K=\sum_{x\ {\rm even}}(1-n_x)+\sum_{x\ {\rm odd}} n_x,\qquad
 \psi=\frac{\Pi\phi}{\|\Pi\phi\|},\quad \Pi=1_{\{|H|\le V^{2/3}\}}.
$$
Here $L=V$ and $\gamma=1$. The mean energy of $\phi$ is zero, and the variance is $V-1$ because all single allowed exchanges produce orthogonal configurations. Thus $\eta^2\le (V-1)V^{-4/3}$. Under normalized trace the second moment is $(V-1)/2$, by counting unequal neighbors. The microcanonical state has trace distance $1-2^{-V}\operatorname{tr}\Pi=O(V^{-1/3})$ from the full tracial state. The shell has vanishing energy-density width. The staggered sum of $(-1)^x(2n_x-I)$ divided by region size starts at $1+o(1)$ on any positive-fraction region and has equilibrium mean $o(1)$.

For any fixed list of regional occupation sums with bounded real weights, (1) holds with constant $w$. Indeed in open-chain Jordan–Wigner variables $H_f$ is the second quantization of the path adjacency $h_f$ and $K$ is a constant plus a quadratic. The transported undressed parent remains in that span. A hopping monomial in the spin basis, including its intervening diagonal string, changes at most two bits. Conjugation by $C$ is diagonal in the same basis. Thus it cannot enlarge the change of a weighted sum $\sum_x b_x n_x$ beyond $2\max_x |b_x|$. The same orbit argument covers the iterated commutators. This reasoning does not assert the same bandwidth for arbitrary parity-odd spin probes.

**Microscopic assumption.** First use $H_f,\phi$. The initial Slater determinant has one-particle projector $(I+D_s)/2$, where $(D_s)_{xx}=(-1)^x$. The relation $D_s h_f=-h_fD_s$ makes the time-dependent projector
$$
 P(t)=\tfrac12(I+e^{-2it h_f}D_s).
$$
The normalized sine modes have entries bounded by $\sqrt{2/p}$ and frequencies $\epsilon_k=2\cos(\pi k/p)$, $1\le k<p$. Pair $k$ with $p-k$. The positive half of the frequencies is rationally independent. In fact $\zeta=e^{2\pi i/p}$ gives $e^{\pi i/p}=-\zeta^{(p+1)/2}$. Each positive frequency is a sign times $\zeta^{a_k}+\zeta^{-a_k}$, where the pairs of nonzero residues are disjoint. A rational relation gives a polynomial of degree at most $p-1$ with zero constant coefficient vanishing at $\zeta$. The prime cyclotomic polynomial forces it to be zero.

For each propagator entry, the time average of the fourth absolute power therefore equals the expectation for a sum of independent variables
$$
 \sum_{k=1}^{(p-1)/2} (u_k z_k+v_k\bar z_k),\qquad |u_k|,|v_k|\le 2/p
$$
with independent uniform circle phases. This follows by expanding the fourth power and integrating the frequencies, without a rate assumption. Each summand has zero mean and modulus at most $4/p$. In a nonzero fourth-order term each index occurs at least twice. For $m=(p-1)/2$ there are at most $m+3m(m-1)$ such terms, giving $O(p^{-2})$. There are $O_b(V)$ pairs of sites at distance at most any fixed $b$. Bounding the fourth power of their maximum by the sum, the averaged maximum deviation of the corresponding entries of $P(t)$ from $I/2$ is $O_b(V^{-1/4})$.

On a fixed spin interval every number-changing expectation vanishes by number conservation. For a number-preserving matrix unit the Jordan–Wigner strings to the left cancel, leaving a finite polynomial in the fields in that interval. For a Slater determinant each normally ordered expectation is the corresponding minor of $P(t)$, by multilinearly expanding in an occupied orthonormal basis and antisymmetrizing. At $I/2$ these are the normalized tracial values. The finitely many polynomials are uniformly Lipschitz on bounded entries, and equivalence of matrix norms in this fixed dimension gives the same averaged-maximum bound for trace distance. Noncontiguous sets of fixed diameter follow by partial trace from a covering interval.

The diagonal circuit fixes $\phi$ up to phase, and pulls any interval observable back into the interval enlarged by at most one site at either end. Duality of trace and operator norms and invariance of the tracial state transfer the maximum estimate to $H$. Projection of $\phi$ into the shell costs at most $\eta$ at every time and the microcanonical correction costs $O(V^{-1/3})$. This proves $m_V=o(1)$ in the precise order of maximum and averaging in the question. Hence (2) applies to the joint measurements, including the initially displaced staggered sums.

## 6. Scope

The criterion uses an additional property of the preparation and its dynamics. Microscopic equilibration by itself can hide macroscopic variance, as in [#271](https://github.com/OpenRSI-Foundation/physics-commons/issues/271). The present sufficient conditions apply to general finite-range Hamiltonians that pass the tests. The example is explicitly reducible to free particles. No necessity, generic chaotic behavior, finite time scale, or uniform result for shrinking bins without rates is claimed. See the [internal review](../review.md) for comparisons.
