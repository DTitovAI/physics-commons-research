# Local diagonal ensembles from a conditional entropy bound

## 1. Results

Use the [PC-14072](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14072) ring. Set $J=J_0>0$, $\hbar=1$, $0<\alpha<1$, $h\ge0$, $c=h/J$ and take the row-sum Kac convention
$$
 W_{ij}=\frac{d(i,j)^{-\alpha}}{\sum_{u\ne i}d(i,u)^{-\alpha}}\ (i\ne j),\qquad W_{ii}=0,
 \qquad H=-\frac J2\sum_{ij}W_{ij}X_i X_j-h\sum_i Z_i .
$$
Here $X,Y,Z$ are Pauli matrices. A constant rescaling of the row sum changes the effective $J$. Write $r(v)=(I+v_x X+v_y Y+v_z Z)/2$. Use the time-averaged density matrix at finite length $L$, including all coherences at equal energies. Compare with the periodic, symmetry-preserving canonical state with the same **mean energy at that length**, including a zero-temperature limit at an endpoint. There is no selection of a pure phase by a boundary field. Convergence below is in trace norm for any fixed window, with the infinite-time average taken first.

**A. Ordered products in a nonzero transverse field.** Let $0<c<1$, $0<a\le\sqrt{1-c^2}$ and $r_\pm=r((\pm a,0,c))$. Start with either $r_\pm^{\otimes L}$. For each fixed $\alpha$, outside a single at most countable set of positive field ratios, the diagonal and matching canonical ensembles have exactly the same local limit
$$
                    \tfrac12 r_+^{\otimes k}+\tfrac12 r_-^{\otimes k}. \tag{1}
$$
For every field in this interval, including possible exceptions, this holds for the canonical ensemble and the parity symmetrization of the diagonal ensemble. At every time, uniformly even for sequences of times diverging arbitrarily rapidly with $L$, the state on $k$ sites is close to some mixture of the two products. Only the weight can remain undetermined. In particular for distinct sites at a fixed separation the limiting $XX$ correlation is $a^2$, the $Z$ mean is $c$, and in (1) the $X$ mean is zero.

There is a contrasting signed plateau. Put $s=(1-\alpha)/(3-2\alpha)$. For times $|t|=o(L^{s/2})$ in fixed units the limiting state on the same window is the **initial** signed product. Thus in the generic case the two orders of limits disagree on $X$. This is a lower bound on the duration, not a switching-time asymptotic. The edge $a=\sqrt{1-c^2}$ consists of pure initial states at limiting ground energy density. Interior points use mixed product preparations at an extensive energy above that edge.

**B. Axial products.** For $c>0$ take $r((0,0,b))^{\otimes L}$ with $-1\le b\le\min(c,1)$. At all times uniformly, in the diagonal ensemble, and in the energy-matched canonical ensemble, the limiting local state is the original product. Negative $b$ uses the negative-temperature part of the finite spin spectrum. The $b=c$ endpoint is included when allowed.

**C. Zero field.** For every homogeneous product, pure or mixed, with one-site Bloch vector $(a,b_y,b_z)$, the diagonal limit is $r((a,0,0))^{\otimes k}$. The canonical limit is the symmetric mixture of the two products with means $\pm |a|$ along $X$. They disagree exactly for $a\ne0$. For $a=0$ the initial transverse polarization can survive the opposite order of limits. For a preparation with nonzero off-diagonal element in the $X$ basis we also give a necessary and sufficient time scale for vanishing time-averaged squared local trace distance to this diagonal limit. The one-site and whole-block scales separate for $0<\alpha\le1/2$. See [the proof and exact finite-size formulas, including (8)](zero.md).

These are partial results. In A the initial products are self-consistent stationary points of the mean-field dynamics. The theorem does not establish thermalization of general precessing pure products at nonzero field, states in chaotic layers or arbitrary quenches near a dynamical critical point.

## 2. A condition on entropy and energy

Write $S$ for entropy in nats and $f(u)$ for the binary entropy of $(1+\sqrt u)/2$ with $0\le u\le1$. Thus $S(r(v))=f(|v|^2)$. Consider a translation-invariant state $\sigma$ with the same energy as a specified product of Bloch vector $(a,0,b)$ and
$$
       S(\sigma)/L\ge f(p),\qquad p=a^2+b^2 .
$$
Set $C=\sum_j W_{1j}\langle X_1 X_j\rangle_\sigma$ and $z=\langle Z_1\rangle_\sigma$. Exactly
$$
                   C+2cz=a^2+2cb. \tag{2}
$$
Evolution preserves the hypotheses. Time averaging preserves them by concavity. The energy-matched Gibbs state exists by continuity of the thermal mean energy between the extremal eigenvalues and has maximal entropy by relative entropy, also at an endpoint. Its translation and parity invariance follow from those of $H$. The energy and entropy comparison also works at $c=0$ with $p=a^2$ for the Gibbs state, since the product along $X$ alone is then a competitor.

For $1\le k\le B/4$, $4B\le L$, measure $X$ on the preceding $B$ sites and retain the conditional quantum state $\omega$ of the next $k$. Write $(x_j,y_j,z_j)$ for its $j$th marginal Bloch vector, $u_j=x_j^2+y_j^2+z_j^2$. Expectations include the classical outcome, and brackets $[\,\cdot\,]$ also average uniformly over $1\le j\le k$. Define
$$
 \epsilon=(B/L)^{1-\alpha}+\sqrt{k/B}.
$$
Constants below may depend on fixed physical parameters. We prove
$$
 \frac{\mathbb E S(\omega)}k\ \ge f(p)-O(B/L),\quad
 [u_j]\le p+O(B/L),\quad
 [x_j^2]\ge C-O(\epsilon). \tag{3}
$$

For the first bound, split the ring, read as a line, into a prefix of length $B$, successive full blocks of $k$ and a final remainder. In the entropy chain rule each full-block conditional entropy is bounded above by conditioning on just its previous $B$ sites and then measuring those sites. These two inequalities follow from strong subadditivity and data processing on the conditioning system. Translation invariance makes the resulting value $\mathbb E S(\omega)$ identical for each block. The two ends cost at most $(B+k)\log 2$. This gives the stated bound after division. By subadditivity and Jensen,
$$
 \mathbb E S(\omega)/k\le [f(u_j)]\le f([u_j]).
$$
The expansion $f(u)=\log 2-\sum_{n\ge1}u^n/(2n(2n-1))$ gives slope at most $-1/2$ and a Jensen gap at least $[ (u_j-[u_j])^2 ]/12$. This proves the second bound without needing a finite slope at one.

## 3. From a long-range interaction to a prediction from the past

Use the classical joint law of the commuting $X$ measurements, writing their outcomes as $\xi_i=\pm1$. For $B/2\le n\le B$ let $q_n=\mathbb E(\sum_{i=1}^n \xi_i/n)^2$. Then
$$
               C\le q_n+O((B/L)^{1-\alpha}). \tag{4}
$$
Indeed translating a row kernel by $d\le B$ changes its $\ell^1$ norm of difference by $O((d/L)^{1-\alpha})$. The part within distance $2d$ of either singularity costs the sum of the first $3d$ power weights, divided by the row sum. Elsewhere the pointwise difference is at most a constant times $d\,r^{-1-\alpha}$ before normalization, for distance $r$ from the first singularity. Replace each spin by its forward $n$-site average in the weighted correlation. Translation invariance and this row estimate bound the change. Each correlation of two averages is at most $q_n$ by Cauchy-Schwarz.

For each fixed $j$ predict $\xi_i$ in the $n$-block by
$$
      d_i=\mathbb E(\xi_i\mid \xi_1,\ldots,\xi_{\max(0,i-j)}).
$$
Its squared norm is at most $\mathbb E x_j^2$ by adding older conditioning sites up to length $B$ and using translation invariance. Measuring the intervening sites and ignoring their outcomes preserves the joint law in question. Residuals $\xi_i-d_i$ are orthogonal at separations at least $j$ and have second moment at most one. The average residual has norm at most $\sqrt{(2j-1)/n}$. Thus
$$
 q_n\le\mathbb E x_j^2+O(\sqrt{k/B}) \quad\text{for each }j .\tag{5}
$$
Equations (4) and (5) prove (3). The use of growing prefixes in this step is essential for the orthogonality assertion.

## 4. Locking the signs across a whole window

Suppose $b=c$, $a>0$, allowing $c=0$. From (2) and (3),
$$
 [u_j]\ge C+z^2-O(\epsilon)=p+(z-c)^2-O(\epsilon).
$$
Keeping the nonnegative remainders proves
$$
 [y_j^2+(z_j-c)^2]=O(\epsilon),\qquad
 [u_j]=p+O(\epsilon). \tag{6}
$$
For $p<1$ fixed, the entropy gap is $O(\epsilon)$ by local Lipschitz continuity of $f$ at $p$. Consequently
$$
 [(u_j-p)^2]=O(\epsilon),\qquad
 \mathbb E D(\omega\Vert\bigotimes_j\omega_j)=O(k\epsilon).
$$
Here $D$ is quantum relative entropy. The second bound uses its identity with the subadditivity deficit. At $p=1$ use $[1-u_j]=O(\epsilon)$ directly, which also controls the squared deviations. In both cases $[(x_j^2-a^2)^2]=O(\epsilon)$.

To control the **same** sign at every site put $U_n$ equal to the average of the last $n$ measured spins. Let $c_n=\mathbb E(U_n\xi_{\rm next})$. Translation invariance gives
$$
       (n+1)^2q_{n+1}-n^2q_n=1+2nc_n .
$$
By (3)–(5) and (2), $q_n=C+O(\epsilon)$ throughout the indicated range (use $[x_j^2]\le p-z^2+O(B/L)\le C+O(B/L)$). Summing the identity from $\lceil B/2\rceil$ to $B-1$ shows that some $n$ there has $c_n\ge C-O(\epsilon)$. For this $n$, $U=U_n$ satisfies $\mathbb E U x_j\ge C-O(\epsilon)$, since shifting the averaging interval by $j-1$ changes a bounded average by at most $2k/n$. It follows that
$$
 [(x_j-U)^2]=O(\epsilon),\qquad
 \mathbb E(|U|-a)^2=O_a(\epsilon).
$$
For the second bound use $||x_j|-a|\le |x_j^2-a^2|/a$. Set $\eta=\operatorname{sgn}(U)$ with either convention at zero. For $v_\eta=(\eta a,0,c)$ and $v_j=(x_j,y_j,z_j)$ we have $[|v_j-v_\eta|^2]=O_a(\epsilon)$.

If $p<1$, the full-rank one-site targets obey $D(r(v)\Vert r(v_\eta))\le C_p|v-v_\eta|^2$ on the Bloch ball, by a second-order expansion near the target and compactness elsewhere. The chain identity for relative entropy with a product reference and Pinsker give
$$
 \mathbb E\|\omega-r(v_\eta)^{\otimes k}\|_1=O_{a,c}(\sqrt{k\epsilon}). \tag{7}
$$
If $p=1$, the infidelity at site $j$ equals $(1-u_j+|v_j-v_\eta|^2)/4$. The commuting one-site target projections give a union bound for the product infidelity, so the pure-state trace distance inequality gives (7) again. Averaging over the data proves closeness to a mixture. Averaging also under parity $Z^{\otimes k}$ gives (1) at the same accuracy. One may take $B$ of order $L^{2s}$ for fixed $k$. Then $\epsilon=O_k(L^{-s})$.

## 5. Finite time and exact time averaging

For clarity a finite algorithm for every $L$ and every local probe $O$ is to solve the linear system
$$
 O=B_0+i[H,K],\qquad [H,B_0]=0.
$$
For Hermitian $O$ use Hermitian unknowns. The commutator map with factor $i$ is skew-adjoint in the real trace inner product, so its range is the orthogonal complement of its kernel. The unique $B_0$ is $\sum_E P_E O P_E$ over **distinct** energies and the answer is its initial expectation. This is the block projection used in [PC-3063](https://github.com/OpenRSI-Foundation/physics-commons/issues/2991). It includes degeneracies and can be expensive. The bounds above avoid diagonalizing a growing matrix.

At every time (6) gives $|\langle Y_1\rangle|=O(\sqrt\epsilon)$ for $k$ fixed. The interaction commutes with $X_1$, so $|d\langle X_1\rangle/dt|\le2h|\langle Y_1\rangle|$. On the indicated plateau $\langle X_1\rangle$ therefore stays within $o(1)$ of its initial value. Since the two components in (7) have opposite nonzero $X$ means, the wrong weight tends to zero.

At a given $L$ the parity blocks of $H/J$ have characteristic polynomials polynomial in $c$. Their resultant is not identically zero. For sufficiently large $c$ the unperturbed field levels of opposite parity differ by at least $2c$ and the interaction perturbation has norm at most $L/2$. The two spectra then do not intersect. Exclude the finite real zero set at each $L$ and take the countable union. Outside it every spectral projection belongs to one parity, hence the diagonal ensemble is parity invariant. At exceptional fields its parity-even predictions still follow. This proves A.

## 6. Axial products

When $0<b\le c$, (2)–(3) imply
$$
 (z-b)^2+2(c-b)(b-z)\le O(\epsilon).
$$
Here $z\le b+O(B/L)$ from $z^2\le[u_j]$. Thus $z\to b$ also at equality $c=b$. The one-site transverse means vanish since their squares are bounded by $[u_j]-z^2$. The case $b=0$ is maximally mixed.

For $b<0$, $C\ge-O(L^{-(1-\alpha)})$. To see this, restore the unnormalized kernel's diagonal to $2-2^{-\alpha}$ (take $L\ge4$). Its profile from zero to $\lfloor L/2\rfloor$ is convex and decreasing. By successive slope differences it is a nonnegative combination of the constant profile and $(j-d)_+$ for $1\le j\le\lfloor L/2\rfloor$. Each triangle is a cyclic autocorrelation of an interval of length $j$, hence positive semidefinite. Removing the diagonal after normalization costs the stated amount. Equation (2) now gives $z\le b+o(1)$, and $z^2\le b^2+o(1)$ gives convergence. In all axial cases the one-site state converges to the target uniformly. The entropy of a fixed block is at least $kf(p)-o(1)$ by (3), and the limiting one-site entropy equals $f(p)$. Equality in subadditivity forces the product on every subsequential limit. This proves B.

## 7. Locating the energy and the temperature

The ground energy per site for $0\le c<1$ tends to $-J(1+c^2)/2$. Indeed, after translation averaging any state, (4)–(5) and the one-spin Bloch ball give $C\le 1-z^2+O(\epsilon)$. Complete the square in (2) and use the pure tilted product for the reverse bound. In family A the excess energy per site tends to $J(1-p)/2$.

Let $s_L(e)$ be the maximal entropy per site at mean energy per site $e$. Throughout $c^2<p<1$, use $e=-J(p+c^2)/2$. The competitor and (3), (6) give $s_L(e)\to f(p)$ at **every** such $e$. The same argument applies at $c=0$. These states have energies interior to the finite system's energy range for all sufficiently large $L$. By the Gibbs variational formula the matching $\beta_L$ is a supergradient of $s_L$ at $e$. Trap it between the two neighbouring secant slopes, take $L\to\infty$ and then shrink the two increments. This yields
$$
               \lim\beta_L=-2f'(p)/J
                    =\operatorname{atanh}(\sqrt p)/(J\sqrt p).
$$
In particular the matching temperature for these mixed products is strictly positive and finite. The comparison is between states with the same energy. Uniqueness of equilibrium among arbitrary time evolutions at that energy is not implied.
