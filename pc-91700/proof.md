# A planar first-return bound for all initial weights

## 1. Statement

For the nearest-neighbor linearly edge-reinforced walk of [PC-91700](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91700), [proposed by Xiaotian Li](https://github.com/OpenRSI-Foundation/physics-commons/issues/17958), start at $0$ in $\mathbb Z^2$, with initial weight $a>0$ on each unoriented edge and increment one per traversal. Let $T$ be the first strictly positive time at 0.

**Theorem.** For every $a\in(0,\infty)$ there is $C(a)<\infty$ with
$$
 \Pr_a(T\ge n)\le C(a)\,\frac{(\log n)^2}{\sqrt n}\qquad(n\ge 2).
$$
This implies the requested bound with power three, changing the constant for small $n$. No uniformity in $a$ or optimality of the logarithm is claimed.

**Inputs and contribution.** [Basu, Dhar, Kozma and Velusamy (BDKV), Theorem 2 and Remark 2](https://arxiv.org/abs/2612.47168v1) give the small-$a$ result with power three in the plane and identify the localization issue. [Wang and Zeng (WZ)](https://arxiv.org/abs/2610.10982v2) prove fractional-moment decay at arbitrary *constant* coupling. We transfer their annulus estimate to independent Gamma couplings using separate concavity implicit in their two-site formulas. We then close the finite-volume recursion accounting for the dependence at its outer cut. We use the [Sabot–Tarrès representation, Theorems 1 and 2](https://arxiv.org/abs/1111.3991) and BDKV Lemma 18. Truncating each stationary ratio separately saves one logarithm. All references to numbered WZ formulas below are to version 2.

## 2. Finite-volume conventions

For deterministic positive couplings $W$ on a finite connected graph sample the potential $\beta$ with law $\nu^{W,0}$ of WZ (7), write $H=2\operatorname{diag}\beta-W$, $G=H^{-1}$, and $G_D=(H_{DD})^{-1}$ on a subset $D$. Put $e^{u_x}=G(o,x)/G(o,o)$ for pin $o$. We use the following finite graph facts.

* The marginal on $D$ is $\nu^{W_{DD},\eta_D}$, with $\eta_D(i)=\sum_{j\notin D} W_{ij}$. Thus marginal potentials on two subsets with no edge between them are independent at fixed weights. Conditioning on a complement gives the Schur-complement law (WZ Proposition 4).
* $G(o,o)$ is independent of the pinned field at fixed weights and $\mathbb E_\beta G(o,o)^s=C_s$ for $0<s<1/2$, with $C_s$ independent of the graph and couplings. Under any nonnegative pinning $\eta$, $\mathbb E_\beta(v^TH^{-1}w)^s\le C_s\|v\|_1^s\|w\|_1^s$ for nonnegative $v,w$, also with diagonal shifts as in WZ Lemma 7, (27).
* All relevant inverses are entrywise nonnegative. Enlarging a principal domain increases inverse entries on the original domain by the Schur formula. Increasing a diagonal entry decreases inverse entries by the resolvent identity.

We first use deterministic $W$, then take original lattice edge weights independently with Gamma law of shape $a$ and rate one. Write $\mathbb E$ for joint expectation in the latter setting. Constants below may depend on $a$, and on a fixed moment exponent when used.

## 3. A comparison at the level of the mean conductance

In any two-terminal connected finite graph with terminals $l,r$ and interior $D$, set
$$
 K=W_{lr}+W_{lD}G_D W_{Dr},\qquad M(W)=\mathbb E_\beta K.
$$
Terms with empty interior are zero. WZ Lemma 8, (31)–(32), gives $0\le M\le\sum_j W_{lj}$ and
$$
 Z(W):=\mathbb E_\beta(e^{u_l/2})\le \min(1,C M(W)^{1/4})\qquad(o=r).
 \tag{1}
$$

**Lemma.** $M$ is concave in each individual edge weight with the others held fixed.

For clarity we spell out the implication of WZ Lemmas 9 and 10. The direct terminal edge enters linearly. For any other edge, retain the terminals and its interior endpoints, and condition on the potentials of the other interior vertices $B$. Their marginal law does not involve the varying weight, by WZ (54). Eliminating $B$ adds $W_{iB}G_BW_{Bj}$ to each retained coupling and shifts diagonals. All these additions are fixed under the variation. The interior inverse here is taken before the terminal pin is applied as a field normalization, using precisely the marginal on $D$ of the full potential.

For an edge from a terminal to one interior endpoint the conditional mean is an additive constant plus $pq/(p+q)$, with one effective terminal coupling $p$ varying at unit speed and the other $q$ fixed, by WZ (58). Its derivative $q^2/(p+q)^2$ is decreasing. For two interior endpoints the conditional mean is an additive constant plus WZ's $F(c)$ in (39), with $c$ the effective edge weight varying at unit speed. The two vectors of terminal couplings $p,q$ stay fixed. Put $\eta=p+q$, $\Delta=p_1q_2-p_2q_1$. For $\eta_1\eta_2>0$, (46) gives
$$
 F'(c)=\Delta^2\,\mathbb E\frac{Y^2}{(\eta_1\eta_2Y+c(\eta_1+\eta_2))^2},
 \qquad Y\sim{\rm IG}(1,\eta_1+\eta_2).
$$
The distribution here is independent of $c$, so the derivative decreases. With one component zero $F$ is constant as in WZ Lemma 9. Connectivity ensures at least one positive component. Averaging preserves these concavities. This proves the lemma.

Consequently for independent positive integrable couplings (including sums over disjoint groups of parallel edges),
$$
 \mathbb E_W M(W)\le M(\mathbb E_W W).
 \tag{2}
$$
This is successive one-variable Jensen. It does not presume joint concavity or permit direct substitution of the mean into the random Green function.

## 4. Small exit factor on a fixed large ball

Use the lattice $\ell^1$ ball $B(x,R)$ with exterior collapsed to a pin and put
$$
 \Psi_R^x=(G_{B(x,R)}\eta_{B(x,R)})_x .
$$
It has the law of $e^{u_x}$ on that wired graph by the marginal identity and the pinned field equation. Take $R=2^j r_0,\ r_0=32$. Follow WZ Definition 3 and §6.1: identify each sphere of radius $2^\ell r_0+1$, $0\le\ell<j$, to a vertex. The last sphere at radius $R+1$ is the wired exterior. This can only increase the pinned half moment, by the finite-graph contraction comparison used in WZ (84) (the Poudevigne-Auboiron monotonicity theorem, applied at each fixed realization of the positive weights). The resulting chain consists of the inner piece and annuli of radii $r=2^\ell r_0$, with interiors at distances $r+2,\ldots,2r$.

By WZ Lemma 13 the relative pinned fields of these blocks are independent at fixed weights. Its proof factors the tree density over the one-vertex joins and works for arbitrary positive weights. The blocks also use disjoint original edge sets. Hence after averaging, the half moment is bounded by the product of the averaged block half moments. The inner factor is at most one. For an annulus the mean couplings are $a$ times the multiplicity on each merged edge. Equations (1)–(2) and WZ (75) with $w_0=a$ give
$$
 \mathbb E_W Z(W)\le C(\mathbb E_W M(W))^{1/4}
 \le C M(\mathbb E_W W)^{1/4}\le C(a)r^{-\alpha(a)}
$$
for some $\alpha(a)>0$. The only use of the constant-coupling annulus estimate is after averaging in (2). Multiplication of the dyadic factors now gives
$$
 \mathbb E[(\Psi_R^x)^{1/2}]\le C e^{-c(\log R)^2}.
 \tag{3}
$$
The statement is local and holds on a square torus whenever the ball and its adjacent edges embed without wraparound.

## 5. Uniform exponential localization on large tori

Fix $s\in(0,1/2)$. Work on the square torus of side $D_0>4R+10$ with graph distance $d$. For any principal domain $\Omega$ and $x,y\in\Omega$ with $d(x,y)\ge R+2$, partition $\Omega$ into
$$
 A=\Omega\cap B(x,R),\quad S=\Omega\cap\{d(x,\cdot)=R+1\},\quad
 C=\Omega\setminus B(x,R+1).
$$
If $S$ is empty the entry vanishes. Otherwise Schur inversion gives
$$
 G_\Omega(x,y)=(G_A W_{AS}(G_\Omega)_{SS} W_{SC} G_C)_{xy}.
$$
At fixed $W$, condition on $\beta_A,\beta_C$. The inverse in the middle has the Schur law with nonnegative pinning, so the bilinear bound of §2 applies to its two nonnegative coefficient vectors. Marginal independence then gives, just as in WZ (87)–(90),
$$
 \mathbb E_\beta G_\Omega(x,y)^s
 \le C_s\,
 \mathbb E_\beta[((G_A W_{AS}{\bf1})_x)^s]\,
 \sum_{z\in C:\,\sigma_z>0}\sigma_z^s \mathbb E_\beta[G_C(z,y)^s],
 \quad \sigma_z=\sum_{w\in S}W_{wz}.
 \tag{4}
$$
Here we also used subadditivity. The first expectation is at most $\mathbb E_\beta[(\Psi_R^x)^s]$ by domain monotonicity. It uses only edges meeting the full ball, disjoint from the edges entering the last sum, since $C$ starts at distance $R+2$ (the marginal for $C$ uses only edges meeting $C$).

**Handling the shared random edge.** In the last sum the factor $\sigma_z^s$ and the conditional Green moment are dependent. With all other edge weights fixed, each edge from $S$ to $z$ raises only $\eta_C(z)$ in the marginal law on $C$. Raising this pin by $h\ge0$ amounts to adding to $\beta_z$ an independent nonnegative variable with Laplace transform
$$
 \exp[-h(\sqrt{1+\lambda}-1)] .
$$
This follows from WZ (8) and the identity
$\sqrt{1+\lambda}-1=\int_0^\infty(1-e^{-\lambda t})e^{-t}t^{-3/2}dt/(2\sqrt\pi)$, or the inverse Gaussian law. The Green entries decrease under this diagonal increment. Thus the moment is decreasing in the sum $\sigma_z$ when the remaining edges are fixed. Negative covariance of opposite monotone functions of a scalar (compare two independent copies) gives
$$
 \mathbb E_W[\sigma_z^s\,\mathbb E_\beta G_C(z,y)^s]
 \le \mathbb E_W[\sigma_z^s]\,\mathbb E G_C(z,y)^s .
 \tag{5}
$$
The averaging uses independence of the summands of $\sigma_z$ from all the other edge weights. The first factor is bounded by $(4a)^s$.

Let $D(t)$ be the supremum of joint expected $s$-powers of principal Green entries over such tori, all principal domains and pairs at distance at least $t$. It is bounded by $C_s$ by §2. There are at most $4(R+2)$ choices for $z$, all at distance $R+2$ from $x$. By (3)–(5) and Jensen,
$$
 D(t)\le C_s\,4(R+2)(4a)^s (C e^{-c(\log R)^2})^{2s} D(t-R-2)
 \quad(t\ge R+2).
$$
Choose the dyadic $R$ once so the factor is below $1/2$. Iteration gives exponential decay uniformly in the remaining torus size. In particular for the full torus, using the independent diagonal normalization in §2 at fixed weights,
$$
 \mathbb E e^{s u_x}=C_s^{-1}\mathbb E G(o,x)^s\le C e^{-c d(o,x)} .
 \tag{6}
$$

## 6. From the field to return times

For the walk started at $o=0$ the Sabot–Tarrès representation uses precisely these independent Gamma weights and the pinned field in §2 (see also WZ (9)–(10) and the ensuing identification). Given them the chain has conductances $W_{ij}e^{u_i+u_j}$. Write $m_i$ for their incident sum and $\pi_i=m_i/\sum_j m_j$. For $x\ne o$, the equation $HG_{\cdot o}={\bf e}_o$ yields $m_x=2\beta_x e^{2u_x}$. For a fixed neighbor $v$ of $o$,
$$
 m_o\ge W_{ov}e^{u_v}\ge W_{ov}^2/(2\beta_v).
$$
The last inequality uses the equation at $v$. Hence for $0<h<\min(a/4,1/8)$, Cauchy–Schwarz gives
$$
 \mathbb E(\pi_x/\pi_o)^h
 \le(\mathbb E e^{4h u_x})^{1/2}
       \big(\mathbb E[(4\beta_x\beta_v)^{2h} W_{ov}^{-4h}]\big)^{1/2}
 \le C e^{-c d(o,x)}. \tag{7}
$$
For the second factor choose a Hölder exponent $p>1$ with $4hp<a$ for the inverse Gamma weight. All positive moments of each $\beta_i$ are uniformly bounded: its annealed one-site Laplace transform from WZ (8) is $(1+\lambda)^{-1/2}(\sqrt{1+\lambda})^{-4a}$, the Gamma law of shape $2a+1/2$, rate one. No independence from $W_{ov}$ was assumed. The first factor uses (6) at $s=4h$.

On the other hand BDKV Lemma 18 on this regular torus with equal starting weights gives
$\mathbb E\sqrt{\pi_x/\pi_o}=1$ for each $x$. Kac's mean return formula and Markov's inequality conditional on the environment imply
$$
 \Pr(T\ge n)
 \le\mathbb E\min(1,1/(n\pi_o))
 \le\sum_x \mathbb E\min(1,\pi_x/(n\pi_o)).
$$
For $d(o,x)\le K\log n$ each summand is at most $n^{-1/2}$ by the half moment. There are $O_K((\log n)^2)$ such sites. For the others use $\min(1,t)\le t^h$ and (7). At most $4(j+1)$ sites have distance $j$, so the outer sum is $O(n^{-1/2})$ on choosing $K=K(a)$ large enough.

For each $n$ take the torus side greater than both $4R+10$ and $2n+4$. The first $n$ steps have the same path probabilities as on $\mathbb Z^2$, since the visited region and its incident edges embed there. The estimates were independent of this choice. This proves the stated planar bound. $\square$
