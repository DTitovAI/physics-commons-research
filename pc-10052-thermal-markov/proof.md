# A logarithmic obstruction to exact quantum Markov approximation in separable thermal spin chains

## 1. Result and relation to the earlier answer

The [PC-10052 question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10052), following [Salzmann, Bergh and Datta, Eq. (8.1)](https://arxiv.org/abs/2405.01532), asks for a positive power of conditional mutual information times a polynomial in the three dimensions. Write $I=I(A:B\mid C)$ in nats and $t$ for half the trace norm distance to exact Markov states $A$–$C$–$B$ on the same systems. [Qingyun Qian's submission #2929](https://github.com/OpenRSI-Foundation/physics-commons/issues/2929) already proposes a negative answer using a single-particle path and classical endpoint bits. Here we prove a strengthening for **local thermal states** and a slower lower bound on any dimension-free modulus. We do not claim priority for the negative answer.

**Theorem.** For every $N\ge3$ there is an open chain of $N$ qubits with only nearest-neighbor interactions of norm at most $1/2$. Let $A,B$ be its first and last qubits and $C$ all intervening spins. Its Gibbs state $\rho_\beta$ satisfies, for $0<\beta\le1/4$,
$$
 0<I\le16N\beta^{2(N-1)},\qquad
 t\ \ge\ \frac{\beta}{72N}. \tag{1}
$$
For $0<\beta\le1/32$ the state is fully separable over the $N$ spins.

Two consequences separate the roles of temperature and dimension.

* At fixed $\beta=1/32$, $t\ge1/(2304N)$ whereas $I$ decreases at least exponentially. Let $\Omega(u)$ be the supremum of $t$ for these fully separable chains at **this one temperature** with $I\le u$. For $0<u\le e^{-2}$,
$$
 \Omega(u)\ge\frac1{10000\log(1/u)}. \tag{2}
$$
Indeed take $N=\lceil\log(1/u)\rceil+3\le3\log(1/u)$. Then $16N\beta^{2N-2}\le N\,16^{-(N-2)}\le e^{-(N-3)}\le u$, using $N\le 2^{N-1}$.
* At $\beta=1/N$, $N\ge32$, one has $d_A=d_B=2$, $d_C=2^{N-2}$, $t\ge1/(72N^2)$ and $I\le16N^{3-2N}$. Even after multiplication by any fixed dimension polynomial, every fixed positive power of this last bound is $o(N^{-2})$. This disproves the proposed inequality within this class of fully separable thermal states, even with condition number at most $e$. Alternatively, fixing $N$ and sending $\beta$ to zero forces an exponent at most $1/(2(N-1))$ whatever finite prefactor is used at that dimension.

The later comparison in [review.md](review.md) distinguishes (2) from the inverse-square-in-$d_C$ example bound of #2929. We do not assert an upper bound matching (2).

## 2. Chain and propagation

Use $X,Y,Z$ for Pauli matrices and define
$$
 g_j=\frac{\sqrt{j(N-j)}}{N},\qquad
 H=\sum_{j=1}^{N-1} g_j\,\frac{X_j X_{j+1}+Y_j Y_{j+1}}2,
 \qquad \rho=\rho_\beta=\frac{e^{\beta H}}{\operatorname{Tr}e^{\beta H}}.
$$
Thus the physical Hamiltonian is $-H$. Each summand exchanges $01,10$ with amplitude $g_j\le1/2$ and kills the other two states. Hence $\log\kappa(\rho)\le\beta(N-1)$ for the ratio $\kappa$ of largest to smallest eigenvalue.

Let $a_j=Z_1\cdots Z_{j-1}(X_j+iY_j)/2$. These annihilators obey the canonical anticommutation relations by the single $Z$ passing through the flip at an earlier site. Direct multiplication gives $H=\sum_{jk}K_{jk}a_j^\dagger a_k$ with $K$ real symmetric, zero except for adjacent entries $g_j$. Thus
$$
 e^{zH}a_j e^{-zH}=\sum_k(e^{-zK})_{jk} a_k
$$
by $[H,a_j]=-\sum_k K_{jk}a_k$, and the creators have the opposite sign in the exponent. Any linear combination of annihilators has operator norm at most the Euclidean norm of its coefficient vector by anticommutation, and likewise for creators.

For completeness the [perfect-transfer identity of Christandl et al.](https://arxiv.org/abs/quant-ph/0309131) follows by representing $K$ on the symmetric subspace of $N-1$ auxiliary spins as $\sum X_j/N$. Between normalized equal superpositions of strings of weights $j-1$ and $j$, counting flips gives $\sqrt{j(N-j)}/N$. Consequently $\|K\|_\infty\le1$ and $e^{-iTK}$ is reflection up to a phase at $T=\pi N/2$, since each auxiliary spin flips. These auxiliary spins are only a proof of the identity.

Take $P=X_1=a_1+a_1^\dagger$, $Q=Z_N=\mathbf1-2a_N^\dagger a_N$. At $s=T/\beta$,
$$
 W=\rho^{is}P\rho^{-is}
$$
is a unitary linear combination of the last annihilator and creator (conjugate phases). It anticommutes with $Q$. Thus
$$
 \|[W,Q]\rho\|_1=2. \tag{3}
$$
We also need bounds in imaginary time. From the same formulas, since $\|e^{\pm\beta K}\|_\infty\le e^\beta$,
$$
 M_P=\|\rho^{-1}P\rho\|_\infty\le2e^\beta\le3,\qquad
 M_Q=\|\rho^{-1}Q\rho\|_\infty\le1+2e^{2\beta}\le5. \tag{4}
$$
These constants are independent of the dimension of the intervening spins.

## 3. Weighted continuity of imaginary powers

For any positive definite density matrices $\rho,\sigma$ in any finite dimension and real $s$,
$$
 \|(\rho^{is}-\sigma^{is})\rho\|_1
 \le (|s|+4+\log\kappa(\rho))\,\|\rho-\sigma\|_1. \tag{5}
$$
In particular no condition number of $\sigma$ occurs. Here is a proof.

Take a mixed matrix representation using eigenvectors of $\sigma$ on the left and of $\rho$ on the right, with eigenvalues $\mu,\lambda$, respectively. This preserves singular values. The matrix on the left of (5) is obtained from $E=\rho-\sigma$ by entrywise multiplication by
$$
 (\lambda^{is}-\mu^{is})\frac{\lambda}{\lambda-\mu}
 =(\lambda^{is}-\mu^{is})\left(
 \frac{\sqrt{\lambda\mu}}{\lambda-\mu}+
 \frac{\sqrt\lambda}{\sqrt\lambda+\sqrt\mu}\right),
$$
with continuous extensions of the products at equality. Indeed the two matrices in this basis have entries $\lambda(\lambda^{is}-\mu^{is})$ and $\lambda-\mu$ times the same basis overlap.

For the first term, split off the factor
$$
 G_{\mu\lambda}
 =\sqrt{\lambda\mu}\frac{\log\lambda-\log\mu}{\lambda-\mu}
 =\int_0^\infty\frac{\sqrt\mu}{\mu+r}\frac{\sqrt\lambda}{\lambda+r}\,dr.
$$
It acts contractively in trace norm. Each of the functions in this inner product has unit $L^2$ norm. Thus the multiplier on a matrix $D$ is $V^*(D\otimes\mathbf1)U$, with $U,V$ attaching the corresponding unit functions to the column and row basis vectors. This proves operator-norm contraction, and the adjoint multiplier has the same property, giving the trace-norm assertion by duality. The residual quotient is
$$
 \frac{\lambda^{is}-\mu^{is}}{\log\lambda-\log\mu}
 =i\int_0^s \lambda^{iv}\mu^{i(s-v)}\,dv.
$$
Each integrand multiplies on the left and right by unitaries. This costs at most $|s|$ in trace norm.

For the second term the difference of phases costs at most two. The remaining multiplier sends $E$ to
$$
 \int_0^\infty e^{-r\sqrt\sigma} E\sqrt\rho\, e^{-r\sqrt\rho}\,dr .
$$
Let $l,h$ be the least and greatest square roots of eigenvalues of $\rho$. Bound the norm of the left factor by one. For the right factor integrate $\sup_{l\le v\le h} v e^{-rv}$. Use $h$ up to $1/h$, $1/r$ up to $1/l$, and $l e^{-rl}$ thereafter. The integral is at most $2+\log(h/l)$. Adding the two terms proves (5).

## 4. Lower bound against arbitrary exact Markov states

For every faithful exact Markov state $\sigma$, set $W'=\sigma^{is}P\sigma^{-is}$. By [Hayden, Jozsa, Petz and Winter, Theorem 6](https://arxiv.org/abs/quant-ph/0304007), on some decomposition $C=\bigoplus_j L_j\otimes R_j$ its blocks are $q_j \sigma_{A L_j}\otimes\sigma_{R_jB}$. The right unitary factor and the scalar cancel in $W'$ on each block. Consequently $[W',Q]=0$ for every $s$, with no locality, basis, or temperature assumptions on the competitor. Singular Markov states are limits of faithful ones on the same systems by making the weights positive and mixing each factor with a vanishing amount of identity state, including any unused block.

Write $B_s=|s|+4+\log\kappa(\rho)$ and $E=\rho-\sigma$. Expand the two unitaries in $W-W'$ one at a time. The first difference gives
$$
 \|(\rho^{is}-\sigma^{is})P\rho^{-is}\rho\|_1
 \le B_s\|E\|_1 M_P,
$$
by moving $\rho$ through its own power and inserting $\rho\rho^{-1}$ just before $P$. The second difference, with $\sigma^{is}P$ fixed on the left, costs at most $B_s\|E\|_1$ by (5) at $-s$. Applying the same insertion for $Q$ in the commutator gives
$$
 2=\|[W-W',Q]\rho\|_1
 \le (1+M_Q)(1+M_P)B_s\|E\|_1
 \le24 B_s\|E\|_1.
$$
Now $\beta B_s\le\pi N/2+4\beta+\beta^2 N\le3N$. Taking the infimum of half the trace norm gives the claimed $\beta/(72N)$. In particular the CMI cannot vanish.

## 5. Small conditional mutual information

For a contiguous interval $J$ of sites the entropy of the spin marginal equals
$$
 S_J=\operatorname{Tr} h(D_J),\qquad
 h(u)=-u\log u-(1-u)\log(1-u),\qquad
 D=(\mathbf1+e^{-\beta K})^{-1}, \tag{6}
$$
where $D_J$ denotes compression to the sites of $J$ and the trace is a one-particle trace. We detail the reduction (compare [Peschel, Eq. (12)](https://arxiv.org/abs/cond-mat/0212631)).

Orthogonally diagonalize $K$. The rotated annihilators still obey the canonical relations and annihilate the vacuum. Their creation monomials on the vacuum give an orthonormal occupation basis. In this basis $H$ is a sum of mode occupations times the eigenvalues. The Gibbs weights factor into Bernoulli weights, giving occupation matrix $D$ in the original basis. For balanced normally ordered monomials with creators in order $i_1,\ldots,i_k$ and annihilators in reverse order $j_k,\ldots,j_1$, expectations are the determinants of $[D_{i_a j_b}]$. Indeed in the diagonal basis both sides vanish unless the two lists contain the same distinct indices, when both equal the signed product of occupations' means. Multilinearity and alternation give the general formula. Unbalanced expectations vanish by number conservation.

For spin operators in a contiguous $J$, local annihilators defined with the string starting at the left edge of $J$ differ from the global ones by the same parity string entirely to the left. It cancels in every even product. Odd expectations vanish by parity. Hence the restricted state has the determinant rule with $D_J$. Rotating its modes to diagonalize $D_J$ reproduces all monomial expectations of independent occupations with those eigenvalues. The monomials span the full matrix algebra, by the inverse string formulas and normal ordering. This proves (6), including for a middle interval.

Put $Y(z)=\tanh(zK/2)$. For $|z|\le1$ one has $\|Y(z)\|_\infty<2/3$, by diagonalizing $K$ and using $\sinh(1/2)/(2-\cosh(1/2))<2/3$. Formula (6) has the analytic continuation
$$
 S_J(z)=|J|\log2-\sum_{r=1}^\infty
 \frac{\operatorname{Tr}[(Y(z)_J)^{2r}]}{2r(2r-1)} .
$$
It is bounded in modulus by $2|J|$. In
$I(z)=S_{AC}(z)+S_{CB}(z)-S_C(z)-S_{ACB}(z)$ the constants cancel.

In the coefficient of degree $k$, expand every $Y$ in powers of $K$. Each trace term is a closed nearest-neighbor walk of length $k$ with marked vertices at the interfaces of successive powers. **Only the marked vertices are constrained to $J$**. Interior steps of a power of $K$ may leave $J$. For a given walk and markings let $a,b$ be the indicators that its marked set contains the first and last site respectively. The signed multiplicity in the four entropies is
$$
 (1-b)+(1-a)-(1-a)(1-b)-1=-ab.
$$
Thus every surviving walk visits both endpoints and must take at least $2(N-1)$ steps. The coefficientwise calculation is finite since each power series for $Y$ begins at degree one. Cauchy's bound on the unit circle gives
$$
 I(\beta)\le8N\sum_{k\ge2(N-1)}\beta^k\le16N\beta^{2(N-1)} .
$$

## 6. Explicit full separability at high temperature

General high-temperature separability is known ([Bakshi et al., Theorem 4.20](https://arxiv.org/abs/2403.16850)). We give an elementary bound for the stated temperature to make the constant checkable.

For a uniformly sampled signed Pauli $R\in\{\pm X,\pm Y,\pm Z\}$ set $D_R=(\mathbf1+3R)/2$. Then $\operatorname{Tr}D_R=1$, $\|D_R\|_1=3$, and every one-spin matrix $M$ satisfies
$$
 M=\mathbb E_R\,(\mathbf1+R)\operatorname{Tr}(D_R M)
$$
by testing the Pauli basis. Tensor this formula over the sites. We need only prove positivity of each coefficient
$Z_N=\operatorname{Tr}[(\bigotimes_j D_{R_j})e^{\beta H}]$
since the matrices $\mathbf1+R_j$ are positive multiples of pure states. Here $Z_k$ denotes the analogous trace for the first $k$ spins keeping the original couplings, with $Z_0=Z_1=1$.

In the exponential series group words by the set of bonds occurring at least once. Its connected runs of consecutive bonds act on disjoint sites. The coefficients factor over runs because the multinomial number of interleavings cancels the exponential factorial, and the trace functional factors. Unused sites contribute one. A run of $\ell$ bonds has real weight $w$ by word reversal and conjugation, and
$$
 |w|\le3^{\ell+1}\left(e^{\beta/2}-1\right)^\ell.
$$
Indeed its functional has norm $3^{\ell+1}$ and summing over the positive multiplicities of its $\ell$ bonds gives the stated product, regardless of their order. All series here converge absolutely in finite volume.

Separating the final site according as it is unused or ends a run gives
$$
 Z_k=Z_{k-1}+\sum_{\ell=1}^{k-1} w_{k-\ell,k} Z_{k-\ell-1}.
$$
Inductively suppose $Z_j/Z_{j-1}\ge1/2$ for all previous indices. Dividing by $Z_{k-1}$, the summands cost at most $2^\ell|w_{k-\ell,k}|$ each. Their total is bounded by $3r/(1-r)$ where $r=6(e^{\beta/2}-1)\le6/63$ for $\beta\le1/32$, using $e^u\le(1-u)^{-1}$. This is at most $6/19<1/2$. The induction proves strict positivity. Normalizing the frame expansion gives the claimed convex mixture of product states. This completes the proof.
