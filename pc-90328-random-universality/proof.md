# The counting constant for random vertex-minor universality

Denis Titov · Independent researcher · PC-90328

## Result and scope

Use labelled vertex-minors, so the surviving vertices are prescribed. Write $\lambda=\log_2 3$, $b=\binom t2$, and $c=\sqrt{2\lambda}$. The random graph below has independent fair edges.

**Theorem.** For all sufficiently large integers $t$, set
$$
 m=\lceil b/\lambda+t^{3/2}\rceil,\qquad u=3t,\qquad
 R=\lceil\sqrt t\rceil,\qquad n_0(t)=t+m+Ru.
$$
With probability $1-2^{-\Omega(t^2)}$, a random graph on $n_0(t)$ vertices has **every** labelled graph on **each** specified $t$-subset as a vertex-minor. The same conclusion holds if $n\ge n_0(t)$ and $n=O(t^2)$. Conversely, when $t\ge(c+\epsilon)\sqrt n$ for fixed $\epsilon>0$, even one fixed labelled target on a specified $t$-set is present with probability $2^{-\Omega_\epsilon(n)}$ or less.

In particular the constant in Conjecture 5.3 of Ascoli et al. [1, arXiv version] is $c$. Indeed, apply the first conclusion at $t=\lfloor(c-\epsilon)\sqrt n\rfloor$ for $0<\epsilon<c$. The converse for universality also follows from deterministic counting. The theorem concerns the leading constant. The size of a minimum transition window is left open.

Taking $t=2k$ and matching targets gives
$$
 N_{\rm P}(k)\ \le\ \frac{2}{\log_2 3}k^2+O(k^{3/2}).
$$
The leading coefficient is about 1.262, compared with $2/\log_2(4/3)$ (about 4.819) from applying [1, Theorem 1.1] at $2k$. Random graphs have the same leading threshold for pairability. In particular random fair edges cannot by themselves give a high-probability quasi-linear construction. **The minimum over all graphs in PC-90328 is still open at the quasi-linear scale.** Counting all graphs on the terminals cannot be used to lower-bound a design required to produce only matchings.

The proof uses many separated Pauli words on a common core. A fresh block of vertices makes the conditional two-word output distribution sufficiently close to a product. A second moment gives a tiny failure probability for one target. The same core works for all targets because disjoint blocks amplify that conditional estimate.

## 1. Binary elimination

All vector spaces and matrices in the proof are over $\mathbb F_2$. For a symmetric matrix $H$, write $[H]$ for its strict upper triangle, viewed as a labelled simple graph. Arbitrary diagonal bits are bookkeeping and can be changed freely.

Represent a graph by a symmetric matrix on a terminal set $S$ and a core $E$,
$$
 \begin{pmatrix}A&B^T\\ B&C\end{pmatrix}.
$$
A word on $E$ has letters $*,0,1$. Delete the stars, let $D$ be the set of other sites, and add the indicated bits $s$ to the diagonal on $D$. When $C[D,D]+\operatorname{diag}(s)$ is invertible, extend its inverse by zeros to an $m\times m$ matrix $P$. Call this word usable. The empty inverse is allowed. The attainable terminal graph is
$$
 [H]=[A+B^TPB].
$$
In fact a one-site pivot on a diagonal one is local complementation and deletion, up to diagonal bits. If all diagonal entries are zero, any edge supplies the invertible pivot $\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)$. Its Schur update adds the two cross products of the outside neighborhoods, exactly the result of three alternating local complementations at the endpoints followed by deletion. For example, exterior incidences $p,q$ to the two endpoints become $p,q+p$, then $q,q+p$, then $q,p$. The off-diagonal update is the sum of the outer squares of $p,q+p,q$. This is $pq^T+qp^T$. An invertible remainder always admits a pivot and Schur complementation preserves the invertibility of the next remainder. This proves attainability by vertex-minors, including when extra uneliminated vertices are present. Equivalently the non-star letters specify the two non-$Z$ Pauli axes on discarded sites, relative to the initial diagonal. Local Clifford corrections suffice for any nonzero-probability outcome. For a matching, a Hadamard at one end of each edge gives Bell pairs.

**Distance identity.** For usable words $a,a'$ with extended inverses $P_a,P_{a'}$,
$$
 \operatorname{rank}(P_a+P_{a'})=\operatorname{dist}(a,a').
$$
Indeed, in the kernel write $y=P_a x=P_{a'}x$. It is supported on the common active sites. The two prescriptions $x_i=(Cy)_i+s_i y_i$ on their respective active sites agree exactly when $y$ vanishes on common sites with differing letters. Thus $y$ is free on equal non-star sites, $x$ is then fixed on the union, and $x$ is free on common stars. This parameterization is bijective, proving the identity.

## 2. A core independent of the terminal target

Fix $S$ and a deterministic partition of the other vertices into a core of size $m$ and $R$ blocks of size $u$, deleting surplus vertices if needed. The partition may depend on $S$ but not on the edges. Expose $A,B,C$ for the core and terminals only. Use independent fair diagonals for $C$ if desired. Equivalently, sample the simple graph and then give it independent virtual loops. These loops affect no assertion of reachability.

Greedy packing in the ternary cube gives a deterministic code of minimum distance $20t$ and cardinality
$$
 K\ge 3^m/\sum_{j<20t}\binom mj 2^j
 \ge 2^{\lambda m-O(t\log t)} .
$$
For instance, with $L=20t$ and $z=L/(2m)\le1$, the denominator is at most $z^{-L}(1+2z)^m\le(2em/L)^L$. All assertions here concern sufficiently large $t$. With probability $1-2^{-\Omega(t^2)}$ all codewords have active matrices of nullity at most $3t$. Indeed a uniform symmetric $l\times l$ matrix annihilates a fixed $q$-space with probability $2^{-lq+q(q-1)/2}$ by changing basis by congruence. There are at most $4\cdot 2^{q(l-q)}$ such spaces by the ordered basis count, since $\prod_{i\ge1}(1-2^{-i})>1/4$ (use the first two terms and the sum of the remaining tail). The failure bound follows for $q=3t$ by union over at most $3^m$ words, with $l<q$ automatic.

Every symmetric matrix has an invertible principal submatrix of size its rank. Choose coordinate vectors whose images form a basis modulo the radical of the associated bilinear form. The restriction to their span is nondegenerate. Turn the other active sites into stars, using a fixed tie rule. We have repaired each codeword using $C$ alone, leaving $K$ distinct usable words separated by at least $14t$. Condition on any such $C$. In particular $B$ still has independent fair entries.

Call a distinct ordered pair short if its repaired distance is below $m/4$. Its fraction among all $K^2$ ordered pairs is at most
$$
 K^{-1}\sum_{j\le m/4}\binom mj2^j
 \le K^{-1}2^{5m/4}=2^{-\Omega(m)}.
$$
For a word define the full column rank lift
$$
 F_a=\binom{I_t}{P_a B}.
$$
For any long pair, the probability over $B$ that $[F_a\ F_{a'}]$ has rank below $2t$ is at most $2^{t-m/4}$. A dependency requires $(P_a+P_{a'})By=0$ for some nonzero $y$, and the distance identity applies. By Markov's inequality, except for probability $2^{-\Omega(m)}$, the fraction of long pairs with this defect is at most $2^{-m/12}$ for sufficiently large $t$. Call the exposed core good if the repair and fraction estimates hold. This event is independent of all unused blocks. No uniform rank claim over every pair is needed.

## 3. Relative bounds for a fresh block

We will use an elementary estimate for off-diagonal Gram entries. Let $T$ be symmetric and let the $u$ columns $x_i$ be independent uniform on prescribed, possibly different cosets of the same space $W$. Suppose the rank of the restriction of $T$ to $W$ is $h$. For each prescribed string of $\binom u2$ bits,
$$
 \Pr\big([X^T T X]=\text{string}\big)
 \le 2^{-\binom u2}(1+2^{3u-h})^u . \tag{1}
$$
Here $X$ has columns $x_i$. To verify (1), the linear functionals $\ell_i=x_i^TT|_W$ are independent random draws from affine translates of an $h$-space. During sequential exposure flag an index when its functional lies in the span of the previous ones. At a flagged step the conditional probability of the flag is at most $2^{u-h}$, and we drop its prescribed bits. At an unflagged step $i$ (indices start at one), earlier functionals have rank $i-1$ minus the number of preceding flags. The chance of meeting the prescribed bits there, even ignoring the requested absence of a flag, is at most two to the negative of this rank. For a pattern with $j$ flags the dropped bits and the later rank deficits together cost at most $2^{2uj}$ relative to $2^{-\binom u2}$. Summing over flag patterns proves (1). This argument does not impose diagonal constraints, including when $T$ is alternating.

For a fixed good core expose one new block. Its fresh edges to $S,E$ form $X=\binom{X_S}{X_E}$ with $u$ columns. Its internal symmetric matrix is $D_0$, independent of $X$ with fair off-diagonal bits. For **each** word independently choose a uniform binary string $d_a$ of length $u$. These extra coins choose allowable measurement axes, with no new edges. For each word set
$$
 H_a=A+B^TP_aB,\quad V_a=F_a^T X,\quad
 D_a=D_0+X_E^TP_a X_E+\operatorname{diag}(d_a).
$$
Delete every other block. By two Schur complements, if $D_a$ is invertible then
$$
 [H_a+V_aD_a^{-1} V_a^T] \tag{2}
$$
is attainable. The coins need only witness existence. In particular different choices for different words do not require simultaneous physical experiments.

Conditional on $X$, each $D_a$ is uniform symmetric. For two distinct words condition only on $V_a,V_{a'}$ at any joint value in their support. Then the columns of $X$ are independent uniform on cosets of
$W=\ker F_a^T\cap\ker F_{a'}^T$, of codimension at most $2t$. The off-diagonal difference of the two $D$ matrices is the Gram string for $T=0_t\oplus(P_a+P_{a'})$. Restriction to $W$ drops rank by at most $4t$ (restricting each argument separately). By (1), the conditional joint law of $D_a,D_{a'}$ is bounded pointwise above by the product of two uniform symmetric laws times
$$
 L_{aa'}=(1+2^{3u+4t-\operatorname{dist}(a,a')})^u. \tag{3}
$$
Indeed the common independent $[D_0]$ makes the first off-diagonal string uniform even given the difference, and the two independent coin strings supply independent diagonals. In particular $L_{aa'}\le2$ for all distinct pairs at sufficiently large $t$, and $L_{aa'}=1+2^{-\Omega(m)}$ or smaller for long pairs.

## 4. One target, then all targets

Fix an arbitrary labelled target $J$. Let $I_a$ indicate that $V_a$ has rank $t$, $D_a$ is invertible, and (2) equals $J$. All probabilities in this section are conditional on a fixed good core, including its terminal edges. Put $p=2^{-b}$. For fixed full rank $V$, with $D$ uniform symmetric,
$$
 p/8\ \le\ \Pr(D\text{ invertible},\ [V D^{-1}V^T]=J+[H_a])\ \le\ p. \tag{4}
$$
To see this, inversion permutes nonsingular symmetric matrices and congruence reduces $V$ to $[I_t\ 0]$. Thus count **all** uniform symmetric matrices with prescribed off-diagonal in the first $t$ coordinates and require nonsingularity. The off-diagonal condition alone costs $p$.

For clarity, a uniform symmetric matrix of order $l$ is nonsingular with probability at least $1/4$. The probabilities $h_l$ obey $h_0=1,h_1=1/2$ and for $l\ge2$,
$$
 h_l=\tfrac12 h_{l-1}+\tfrac12(1-2^{1-l})h_{l-2}.
$$
Pivot on a leading one, or for a leading zero pair it with the first available one in its row. The remaining symmetric block is uniform after the Schur translation. Induction gives $h_l\ge\prod_{i=1}^l(1-2^{-i})>1/4$. Now fix even the entire leading $t$-square and eliminate its nondegenerate part by a congruence and a Schur complement. If its radical has dimension $r$, the remaining matrix has the form
$\left(\begin{smallmatrix}0&U\\U^T&Y\end{smallmatrix}\right)$
with $U$ uniform of size $r\times (u-t)$ and $Y$ independently uniform symmetric. With probability at least $1-2^{r-(u-t)}\ge 1/2$, $U$ has full row rank. Put it in the form $[I_r\ 0]$ by a basis change at the bottom. Invertibility is then equivalent to that of the remaining $(u-t-r)$-square of the transformed $Y$ (solve the first $r$ equations first). This gives (4).

Each $V_a$ alone is uniform because $F_a$ has column rank $t$. It has full row rank with probability at least $1-2^{t-u}$. Write $p_a=\mathbb E I_a$, so $p/16\le p_a\le p$. Two conclusions now follow.

* For any distinct pair, even if the lifts have a dependency, (3) and the upper bound in (4) give $\mathbb E I_a I_{a'}\le 2p^2$ after conditioning on both couplings and averaging. The full-rank requirement in $I_a$ matters here.
* For long pairs with joint lift rank $2t$, the couplings are independent uniform. Applying (3) conditionally and then integrating gives
$\mathbb E I_a I_{a'}\le(1+2^{-\Omega(m)})p_a p_{a'}$.
Here the exact marginal means are retained. Replacing them by approximations accurate only to $2^{-\Omega(t)}$ would be insufficient for the final amplification.

Thus $Y_*=\sum_a I_a$ has mean $\mu\ge Kp/16$ and
$$
 \frac{\operatorname{Var} Y_*}{\mu^2}
 \le \frac{1}{\mu}+2^{-\Omega(m)}
 \le 2^{-\lambda t^{3/2}+O(t\log t)}+2^{-\Omega(m)}
 \le 2^{-t^{3/2}}
$$
for all sufficiently large $t$. The first term accounts for the diagonal, and the exceptional fraction of distinct pairs is exponentially small in $m$. Chebyshev bounds the probability of no hit by the same expression, uniformly in $J$.

For this $S,J$, success trials on different blocks use disjoint independent edge sets and independent coins, conditional on the core. Edges joining blocks never enter. Failure on all blocks therefore costs at most $2^{-Rt^{3/2}}\le 2^{-t^2}$. If the graph itself fails to realize $J$, every choice of coins fails. Hence the same bound applies to that graph event. Union over $2^b$ targets **after** amplification, add the bad-core probability once per $S$, and then union over at most $n^t=2^{O(t\log t)}$ terminal sets. This gives the asserted failure bound. No independence between terminal sets or between targets has been assumed.

## 5. Converse, including singular measurement patterns

Here is a counting argument that also covers a single prescribed matching. We include details to avoid counting only invertible Schur patterns. In the binary symplectic representation, an $n$-qubit stabilizer up to signs is a Lagrangian subspace of pairs $(x,z)$ with form $x^Tz'+z^Tx'$. The graph with adjacency $G$ corresponds to $z=Gx$. Diagonal changes are local phase gates. A local Clifford acts on each binary pair by one of the six invertible two-by-two matrices, permuting the three Pauli lines.

Take a uniform Lagrangian $L$. The number of Lagrangians in dimension $2l$ is
$Q_l=\prod_{i=1}^l(2^i+1)$.
Count pairs of such a space and a nonzero vector in it. Each fixed nonzero vector belongs to $Q_{l-1}$ spaces by symplectic reduction, so $Q_l(2^l-1)=(2^{2l}-1)Q_{l-1}$. Transversality to $x=0$ has probability
$2^{n(n+1)/2}/Q_n=\prod_{i=1}^n(1+2^{-i})^{-1}\ge e^{-1}$.
Conditional on it, $L$ is the graph of a uniform symmetric matrix, hence yields the desired simple random graph up to local phase gates.

For a fixed Pauli word on the discarded sites, let $M$ be the direct sum of its chosen one-dimensional lines, zero on $S$. The projected terminal stabilizer is the reduction
$((L\cap M^\perp)+M)/M$ in $M^\perp/M$. Indeed the stabilizers commuting with the projections survive, the measured lines become stabilizers, and restriction discards them. This isotropic space has dimension $t$, since $\dim(L\cap M^\perp)=t+\dim(L\cap M)$. Signs of outcomes do not change the subspace. Before the transversality conditioning it is uniform Lagrangian by invariance under arbitrary terminal symplectic maps, which act transitively by extending bases to symplectic bases.

Every successful adaptive protocol has a nonzero branch specifying one word and local Cliffords at the terminals. On that branch one can move all operations at distinct sites past one another and absorb the discarded local Cliffords into their Pauli axes. This also covers vertex-minors by the graph-state correspondence [2,3]. Consequently the probability of a specified target is bounded by
$$
 e\,3^{n-t}6^t/Q_t
 \le e\, 2^{\lambda n-t(t-1)/2}.
$$
This proves the converse. For universality alone the $3^{n-t}6^t$ count already bounds the number of labelled graphs reachable on a prescribed set, without randomization.

## Literature and limits

1. R. Ascoli, B. Frederickson, S. Frederickson, C. McFarland and L. Post, [Almost all graphs are vertex-minor universal](https://arxiv.org/abs/2602.09049v2), Theorem 1.1 and Conjecture 5.3. Their upper obstruction and lower construction delimit the interval for the conjectured constant.
2. M. Cautrès et al., [Vertex-minor universal graphs for generating entangled quantum subsystems](https://arxiv.org/abs/2402.06260). See also N. Claudet, M. Mhalla and S. Perdrix, [arXiv:2309.09956](https://arxiv.org/abs/2309.09956) on pairability.
3. S. Bravyi et al., [arXiv:2211.06497](https://arxiv.org/abs/2211.06497). For the labelled vertex-minor formulation and Clifford and Pauli scope see the [PC-90328 statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90328).
4. T.-W. Chao and Z. Xu, [Vertex-minor universality of a random graph](https://arxiv.org/abs/2603.13600), concerning general edge probabilities.
5. J. Tripodo, [Two-point concentration for edgeless vertex-minors of random graphs](https://hexagonmath.org/2612.00113v1), especially §1 and the Lagrangian counting approach. That paper treats an edgeless target on a freely chosen subset with a much finer window. The forward proof here uses a separated core, conditional relative Gram estimates and disjoint blocks to treat all labelled targets on all prescribed subsets. The converse uses the same general symplectic counting viewpoint.

This is a nonconstructive size bound. No running-time bound for finding settings and no improvement to the general lower bound for specially designed pairable graphs is claimed.
