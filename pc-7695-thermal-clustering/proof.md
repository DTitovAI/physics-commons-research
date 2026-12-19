# From a localized Gibbs joining operator to exponential clustering in one dimension

## The result

Consider finite intervals of the spin chain with Hamiltonians $H=\sum_X\Phi(X)$, finite-dimensional sites of dimension at most $d$, and
$$
                 \sup_i\sum_{X\ni i} e^{\mu\,{\rm diam}(X)}\|\Phi(X)\|\le J   \tag{1}
$$
for $\mu>0$. The interactions can vary with the interval, and can be noncommuting. Write $\rho_H$ for the normalized Gibbs state at a fixed $0<\beta<\infty$ and $\rho_H(A)$ for its expectation on $A$.

**Theorem.** There are constants $C<\infty$, $\lambda>0$ depending only on the above bounds and $\beta$ such that, for arbitrary operators on a left and a right subinterval separated by $r$ unused sites,
$$
             |\rho_H(AB)-\rho_H(A)\rho_H(B)|
                      \le C\|A\|\|B\|e^{-\lambda r}.               \tag{2}
$$
There is no prefactor depending on either interval length. For two arbitrary supports of bounded cardinalities the conclusion holds with an additional constant depending on the cardinalities and $d$, using the minimum site distance minus one. This gives a proposed affirmative answer to [PC-7695](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7695).

The proof uses two different estimates. A fixed number of cuts gives a small correlation bound at some finite scale. A single cut with an expansion by radius converts that bound into (2). All operator norms below are spectral norms. Until the last step $A,B$ are Hermitian contractions.

## 1. Input at a single cut

If $H_L,H_R$ keep precisely the terms contained in the two sides, we use
$$
 e^{-\beta H}=E(e^{-\beta H_L}\otimes e^{-\beta H_R})E^\dagger,\qquad
 \|E-E_j\|\le K e^{-a j},\qquad
 c\,1\le E_j^\dagger E_j\le C_0\,1.                              \tag{3}
$$
Here $E_j$ acts on at most $j$ sites immediately on each side, $j\ge1$, $a,c>0$, and the same order bounds hold for $E$. All constants are independent of the cut, the Hamiltonian in the class and the length. No particular ordering of the two Gibbs matrices in positive operator order is required. The [joining lemma](joining.md) proves (3) from real-time quantum belief propagation and (1). It applies unchanged to every restricted interval. This last uniformity is essential.

Let $f(r)$ be the supremum of the absolute covariance for Hermitian contractions supported to the left and right of a gap of at least $r$ sites, over this entire class, including all finite interval sizes. Thus $f$ is nonincreasing, $f\le2$. Scalar observables give zero. We will use $f$ for large operators on end blocks as well as for small probes.

## 2. Smallness at a finite scale

We first prove $f(r)\to0$ with no prescribed rate. Choose an integer $m\ge1$ and a width $j$. Use $m$ cuts dividing the chain into $m+1$ blocks. If the gap is at least $2mj$, the cut windows of radius $j$ can lie disjointly inside that gap, consecutive cuts being $2j$ sites apart. Apply (3) first to the full interval at the first cut, then to its right factor at the second cut and so on. For the tensor product $\omega$ of the normalized block Gibbs states the full state is
$$
           P\omega P^\dagger/\mathrm{Tr}(P\omega P^\dagger),
                 \qquad P=E^{(1)}\cdots E^{(m)}.
$$
Each joining operator is that of the appropriate remaining interval, with identity on the earlier blocks. An interaction crossing more than one cut is removed at the first cut it crosses. Replace every operator by its radius-$j$ approximation to get $P_j$ and the corresponding normalized state. For fixed $m$ the two states differ in trace norm by at most $K_m e^{-a j}$ uniformly. Indeed telescoping costs at most $m C_0^{(m-1)/2} K e^{-a j}$ in operator norm. Multiplication by the two outer factors costs at most $2 C_0^{m/2}$ in trace norm, and normalizing costs at most $2c^{-m}$ since both success traces are at least $c^m$. We allow $K_m$ to grow exponentially in $m$.

For the truncated product the supports are disjoint and miss $A,B$. Expectations therefore reduce to traces in $\omega$ with insertions
$$
                F_i=(E_j^{(i)})^\dagger E_j^{(i)},\qquad
                          c\,1\le F_i\le C_0\,1 .
$$
Integrate out block $i$ from the left, sending an operator $M$ on its incoming portion to
$$
 T_i(M)= (\omega_i\otimes{\rm id})[(M\otimes 1)F_i]
$$
on the next block. The first input can use the entire support of $A$. For later blocks it uses only the previous cut's portion. In each case the incoming portion and the current cut are disjoint. Thus for $M\ge0$ the factors commute and
$$
                  c\,\omega_i(M)\,1\le T_i(M)\le C_0\,\omega_i(M)\,1.    \tag{4}
$$
No factorization inside a block is assumed.

Propagate a numerator $N$ starting at $A$ and a denominator $D$ starting at $1$ by these same maps. If $lD\le N\le uD$, put $s=\omega_i(N)/\omega_i(D)$. Then (4) on $N-lD$ and $uD-N$, and the upper bound for $T_i(D)$, give
$$
 [l+(c/C_0)(s-l)]T_i(D)\le T_i(N)
                \le [u-(c/C_0)(u-s)]T_i(D).
$$
The order interval starts at $[-1,1]$ and contracts in width by $1-c/C_0$ per cut. In the last block, center $N$ at $\omega_{m+1}(N)/\omega_{m+1}(D)$ times $D$. The resulting operator lies between plus and minus the final width times $D$. It commutes with $B$, which is disjoint from both incoming operators. Multiplying by $B$ and tracing therefore bounds the normalized covariance by the final width. We have proved
$$
                 f(2mj)\le 2(1-c/C_0)^m+3K_m e^{-a j}.           \tag{5}
$$
Choose $m$ large for a specified tolerance, and then $j$ large at that fixed $m$. This proves smallness. We do not claim that optimizing (5) gives (2).

## 3. The one-cut expansion

Fix integers $L>l\ge1$ to be chosen independently of $r$. For $r\ge L+l$ cut after the first $L$ unused sites following the left probe. Denote the normalized isolated Gibbs states by $\rho_L,\rho_R$, with the subscript $L$ here indicating the whole left factor. Write $\omega=\rho_L\otimes\rho_R$, $z=\omega(E^\dagger E)\in[c,C_0]$, $R=r-L$, $b=\rho_H(B)$ and $b_0=\rho_R(B)$. Define
$$
 X=A-\rho_L(A)1,\qquad
 \mathcal D_j(Y)=E_j^\dagger(Y\otimes1)E_j,\qquad
 D_j(Y)=(\rho_L\otimes{\rm id})\mathcal D_j(Y).
$$
For $Y=X$ or $1$ write $T_l(Y)=D_l(Y)$ and $T_j(Y)=D_j(Y)-D_{j-1}(Y)$ for $j>l$. These Hermitian operators on the right are supported in the first $j$ sites. With a uniform constant $M$ independent of $l,L,r$ we have the bounds
$$
\begin{array}{c|cc}
 & j=l & j>l\\ \hline
 \|T_j(1)\|\le u_j & C_0 & M e^{-a j}\\
 \|T_j(X)\|\le d_j & C_0 f(L-l) & M e^{-a j}.
\end{array}                                                       \tag{6}
$$
Indeed the difference estimates follow from (3), $\|X\|\le2$ and contractivity of partial expectation. For the leading term $E_l$ commutes with $A$. Taking the matrix element of $E_l^\dagger E_l$ in any unit vector on the right gives a left observable $G$ of norm at most $C_0$ on the last $l$ left sites. The corresponding matrix element of $D_l(X)$ is exactly the covariance of $A,G$ in $\rho_L$. Taking the supremum over unit vectors proves (6) without a support-dimension factor.

For $j\le R$ the localized joining operator misses $B$. For $Y=X$ or $1$ and $|b'|\le1$, telescoping to $R$ therefore gives
$$
 z\rho_H(Y(B-b'))=
     \sum_{j=l}^R \rho_R(T_j(Y)(B-b'))+O(e^{-aR}).                 \tag{7}
$$
Here $Y$ is embedded on the left, and we used (3) only once for the remainder. The error is uniform. Setting $Y=1$, $b'=b_0$ yields
$$
 |b-b_0|\le c^{-1}\sum_{j=l}^R u_j f(R-j)+O(e^{-aR}).              \tag{8}
$$
With $Y=X$ and $b'=b$ the left side of (7) is $z$ times the desired covariance, regardless of the centering of $A$. Split $B-b=(B-b_0)+(b_0-b)$. By (8) and $D_*=\sum_{j\ge l}d_j$,
$$
 f(r)\le\sum_{j=l}^{r-L}\left(c^{-1}d_j+c^{-2}D_*u_j\right)
                            f(r-L-j)+C_1 e^{-a(r-L)}.              \tag{9}
$$
We may use an indicated gap of $r$ within any larger one. Thus the supremum defining $f(r)$ is covered. Centering on the right with the full mean and accounting for the isolated mean by (8) prevents a constant error floor.

## 4. Exponential rate

The sum of the nonnegative coefficients in parentheses is at most
$$
              (c^{-1}+c^{-2}\sum_{j\ge l}u_j)
                      \left(C_0 f(L-l)+\sum_{j>l} M e^{-aj}\right).
$$
The first factor is uniformly bounded. Choose $l$ large and then $L-l$ large by (5) to make this product strictly smaller than one. Keep these two integers fixed. The coefficients $p_j$ in (9) have exponential tails. By continuity at zero there is $0<\lambda<a$ such that
$$
                         \sum_{j\ge l}p_j e^{\lambda(L+j)}=q<1.
$$
Multiply (9) by $e^{\lambda r}$. The inhomogeneous term is bounded by $C_1 e^{aL}$, and every argument $r-L-j$ is strictly smaller than $r$. Induction gives a uniform bound on $e^{\lambda r}f(r)$ by the maximum of $2e^{\lambda(L+l)}$ and $C_1 e^{aL}/(1-q)$. This proves (2) for Hermitian ordered probes. Splitting real and imaginary parts costs at most a factor four for general probes.

## 5. Arbitrarily positioned finite supports

For nonempty disjoint supports of cardinalities $p,q$, expand each operator into products of single-site matrix units. There are at most $d^{2(p+q)}$ product terms in the double expansion, with coefficients bounded by $\|A\|\|B\|$. In each term sort the sites and group consecutive sites of the same color into runs. Distinct successive runs are separated by at least the minimum distance between the original supports. Telescoping (2) across the gaps replaces the joint expectation by the product of the run expectations at a cost at most $(p+q)C e^{-\lambda r}$. Apply the same operation to the runs of each color separately, which are at least as far apart. The run products agree and all factors have norm at most one. Summing proves the stated bounded-cardinality version. Empty supports give zero. Overlapping supports, if included at distance zero, require just the trivial bound.

Every scale choice was made at fixed inverse temperature. The argument does not claim a sharp dependence on temperature or control of a ground-state limit.

## 6. Stronger block conclusions

For two ordered intervals $A,B$ (now subsystem labels) separated by $r$ sites in the same arbitrary finite chain, one also has, for some $C',\lambda'>0$,
$$
 \|\rho_{AB}-\rho_A\otimes\rho_B\|_1 + I(A:B)_\rho
                \le C' e^{-\lambda' r}.                          \tag{10}
$$
Here the marginals are those of the full Gibbs state, the norm is the trace norm and $I$ is ordinary quantum mutual information. Neither constant depends on either block length. We prove this in two steps. The block-size uniformity of (2) is essential.

**Trace norm.** Cut the gap into $L=\lfloor r/2\rfloor$ and $r-L$ unused sites. Use (3) at that cut with $1\le j\le L$. The normalized state made using $E_j$ differs from the full one by at most $C_2 e^{-aj}$ in trace norm by the one-cut product estimate in Section 2. To get its $AB$ marginal we only need the input
$$
                 (\rho_L)_{AC}\otimes(\rho_R)_{DB}
$$
where $C,D$ are the $j$-site left and right parts of the joining window. Indeed all other partial traces commute with this localized operation. Replace the first factor by $(\rho_L)_A\otimes(\rho_L)_C$. The input trace norm change is at most
$$
                     d^{2j} C e^{-\lambda(L-j)} .
$$
For this, expand just the difference on $AC$ in matrix units on $C$. Each coefficient on $A$ has trace norm bounded by the right hand side of (2) for unit norms and gap $L-j$, by duality against arbitrary contractions on $A$ and the transposed matrix unit on $C$. The matrix units themselves have trace norm one. No expansion on $A$ is used. Equation (2) is applied to the isolated left Gibbs state.

The map of multiplying by $E_j,E_j^\dagger$ and tracing out $C,D$ increases the difference by at most $C_0$. The normalizations agree since the $CD$ input was preserved and the success trace is at least $c$. After replacement the output is exactly a product between $A$ and $B$. If a state is within trace norm $\delta$ of any product, it is within $3\delta$ of the product of its own marginals by trace contraction and the triangle inequality. Choose $j=\lfloor\eta r\rfloor$ with $0<\eta<\lambda/[2(\lambda+2\log d)]$ for all sufficiently large $r$. Both errors are exponentially small. Absorb shorter gaps into the constant.

**Mutual information.** Order sites of $A$ from farthest to nearest to $B$. For the site $i$ at distance $r+1+k$ from $B$ let $A_{<i}$ denote its predecessors. Chain rule expresses $I(A:B)$ as the sum of
$$
       S(i\mid A_{<i})_\rho-S(i\mid A_{<i}B)_\rho .
$$
The first entropy is also the conditional entropy of $i$ given $A_{<i}B$ in the product $\rho_{A_{\le i}}\otimes\rho_B$. The half trace distance $\epsilon_i$ from the actual joint marginal is at most $\min(1,C_3 e^{-\lambda_3(r+k)})$ by the trace bound, since $A_{\le i}$ is the far prefix. By [Winter, Lemma 2](https://arxiv.org/abs/1507.07775) each summand is bounded above by
$$
     2\epsilon_i\log d+(1+\epsilon_i)
                     h_2\left(\epsilon_i/(1+\epsilon_i)\right)
       \le C_d\sqrt{\epsilon_i},
$$
with binary entropy in matching log units. Only the single-site dimension enters. Summing the geometric series over $k$ gives (10). A direct entropy continuity bound on the whole left block would lose the claimed uniformity.

For comparison [Scandi and Alhambra, Theorem 7](https://arxiv.org/abs/2612.13803) already obtain exponential ordinary covariance in their translation-invariant setting and mention work in preparation in the non-translation-invariant case. We make no claim of priority for exponential covariance. The construction here never compares a region to its translate. Equation (10) concerns unconditional correlations after discarding the buffer. It does not claim a multiplicative operator estimate or describe a conditional mutual information with the buffer retained.
