# Rank five near a separable boundary and a limit of the reversed-block method

Denis Titov · Independent researcher · PC-90449

## 1. Statements

Write $\Gamma$ for partial transpose on Bob. A Hermitian form is 2-block positive if it is nonnegative on all vectors of Schmidt rank at most two. Use the distillation criterion in the [problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90449), with Alice's systems grouped together and Bob's grouped together across copies.

Consider the family of [Lei, Song, Chen and Liu, v1](https://arxiv.org/abs/2608.03710v1), Proposition 5. In $\mathbb C^3\otimes\mathbb C^3$ put
$$
 \Omega=\sum_{i=0}^2|ii\rangle,\quad e=(|00\rangle+|11\rangle-2|22\rangle)/\sqrt6,\quad
 P=(I+F)/2-|\Omega\rangle\langle\Omega|/3 ,
$$
where $F$ swaps the two qutrits. Set
$$
 \rho(x)=\frac{1-x}{4}(P-|e\rangle\langle e|)+x|e\rangle\langle e|,
\quad
 c=\frac{24\sqrt2-33}7,\quad a=\frac{33-12\sqrt6}{25},\quad b=\frac3{11},
\quad t=\frac{a-c}{b-c}.
$$

**Theorem 1.** For every $n\ge1$ and
$$
 x_n=\frac{na-tb}{n-t}\ \le x<a,
$$
the state has rank five, is NPT, and $(\rho(x)^\Gamma)^{\otimes m}$ is 2-block positive for every $1\le m\le n$. More generally the product of the partial transposes at $x_i\in[c,a]$ is 2-block positive if $\sum_i (a-x_i)/(b-x_i)\le t$.

In particular **the fixed Example 6 at $x=1/7$ is undistillable through six copies**. The proof covers unrestricted Schmidt-rank-two vectors in the full grouped space. The guarantee shrinks as $a-x_n=t(b-a)/(n-t)$. No positive fixed distance from $a$ is certified by this formula for unbounded $n$.

**Theorem 2.** Let $R$ be supported on the symmetric subspace of two equal-dimensional systems. Suppose $R=C(|u\rangle\langle u|)$ with $C=L\otimes M$ a product of CP maps. If for every $z$ the reversed block
$$
 \begin{pmatrix}R&C(|z\rangle\langle u|)\\ C(|u\rangle\langle z|)&C(|z\rangle\langle z|)\end{pmatrix}
 \succeq0, \tag{1}
$$
then $R$ is separable. This holds for arbitrary finite auxiliary dimensions, arbitrary pure input and no normalization constraints. It excludes applying this particular all-copy certificate to the NPT members in Theorem 1, even with arbitrary local maps. It does not prove distillability.

## 2. The one-copy test without a search over complex projections

Here is a short derivation of the endpoint from Lei et al., Proposition 7. Put $\lambda=(1-x)/4$, $\alpha=x/(3\lambda)$, $\beta=1-2\alpha$, $D_0=\mathrm{diag}(1,1,-2)$. Direct partial transposition gives
$$
 \frac2\lambda\rho(x)^\Gamma
 = I+|\Omega\rangle\langle\Omega|-\frac23 F
       +\frac{3\alpha-1}3(D_0\otimes D_0)F.
$$
The range of $\rho(x)$ for $0<x<1$ is the five-dimensional range of $P$. Identify a vector with its coefficient matrix $W=\begin{pmatrix}U&s\\ r^T&z\end{pmatrix}$, with $U$ of size two. The squared norm is Frobenius and Schmidt rank equals matrix rank. For $0<x\le a$, the rescaled form is bounded below by
$$
 \alpha\|U\|_F^2+\beta(\|s\|^2+\|r\|^2)+(4\alpha-1)|z|^2+
 |\operatorname{tr}U+z|^2. \tag{2}
$$
Indeed the upper block has swap coefficient $\alpha-1$, the two cross blocks have coefficient $-2\alpha$, and the last entry is fixed by the swap. The inequalities are equalities on diagonal matrices.

For $z=1$, unrestricted minimization in (2) gives $4\alpha-1+\alpha/(2+\alpha)$, attained at $U=-I_2/(2+\alpha)$, $s=r=0$. This is negative below $a$ and vanishes at $a$, where $\alpha=\sqrt6/2-1$. If $z=0$ the form is nonnegative. This proves the NPT assertion.

Now set $x=c$, so $\alpha=(\sqrt2-1)/2$ and $\beta>0$. For rank at most two choose a nonzero right kernel vector of $W$. Its upper part cannot vanish if $z\ne0$. Scale $W$ to $z=1$. In the lower bound (2) we may conjugate $W$ by a block unitary on the upper two coordinates, and rescale the kernel vector, to give it coordinates $(1,0,w)$. Only (2) needs this unitary invariance. Write $h=|w|^2$. We have $r_1=-w$ and $U_{11}=-w s_1$, numbering these upper coordinates 1 and 2. Thus the cost of $U_{11}$ is at least $(\alpha+\beta/h)|U_{11}|^2$ for $h>0$, and $U_{11}=0$ at $h=0$. Drop the other off-diagonal costs. Minimizing the two remaining diagonal variables gives the lower bound
$$
 4\alpha-1+\beta h+
 \frac{1}{1+1/\alpha+h/(\alpha h+\beta)}. \tag{3}
$$
This uses $\min_{u,v}(A|u|^2+B|v|^2+|1+u+v|^2)=1/(1+1/A+1/B)$, by completing squares. The magnitude of the last term's derivative in (3) is at most $1/[\beta(1+1/\alpha)^2]<\beta$. Hence the minimum occurs at $h=0$, where it is $(4\alpha^2+4\alpha-1)/(1+\alpha)=0$. The diagonal rank-two test with entries $0,-1/(1+\alpha),1$ attains zero, and gives negativity below $c$ with the corresponding $\alpha$. This proves the needed one-copy endpoint, including complex kernel directions.

## 3. Two separable endpoint decompositions

For $0\le q\le1/2$ take the unit vector
$$
 v=(\sqrt{1/2-q},i/\sqrt2,\sqrt q)^T.
$$
Since $v^Tv=0$, $v\otimes v$ belongs to the range of $P$. Average its projector by the same **real planar** orthogonal transformation on the first two coordinates of both factors. The average is separable. In the traceless planar symmetric sector, the mixed planar–last sector, and the line through $e$, the weights **per dimension** are
$$
 u(q)=\tfrac12-q+q^2/4,\qquad v_1(q)=q(1-q),\qquad w(q)=3q^2/2. \tag{4}
$$
In detail, the latter two total squared lengths are $2q(1-q)$ and $3q^2/2$. Subtract them from one for the first sector. The two planes transform by angles $2\theta,\theta$ respectively. Averaging annihilates cross terms, and reflection interchanges the two complex rotation characters in each plane. Thus each plane gets a scalar times its identity. One can use five equally spaced rotations and their five reflected versions, as the frequencies $0,\pm1,\pm2$ are distinct modulo five.

At $q=(4-\sqrt6)/5$ one has $u=v_1$ and $w=a$, giving $\rho(a)$. Mixing the averages at $q=0,1/2$ with probabilities $3/11,8/11$ gives $u=v_1=2/11$ on average and $w=b$, giving $\rho(b)$. Consequently both $A=\rho(a)^\Gamma$ and $B=\rho(b)^\Gamma$ are separable positive operators, since partial transpose conjugates the second vector of each product term.

## 4. Tensor budget

Let $A_i,B_i$ be separable positive operators on pair $i$, and suppose $A_i-t_i B_i$ is 2-block positive with $t_i>0$. For any Schmidt-rank-at-most-two vector on the grouped cut, let $f(S)$ be the expectation of the product having $B_i$ at sites in $S$ and $A_i$ elsewhere. All $f(S)\ge0$. For $i\notin S$,
$$
 t_i f(S\cup\{i\})\le f(S). \tag{5}
$$
To prove it expand all factors except the $i$th into positive sums of product projectors. Contraction against the resulting product bras on the two sides leaves a sum of at most two product vectors at $i$. Apply the one-site inequality term by term. This argument preserves the Schmidt-rank restriction without assuming the original vector factors across sites.

If $s_i\ge0$ and $\sum_i s_i/t_i\le1$, define $C_k=\sum_{|S|=k} f(S)\prod_{j\in S}s_j$. Counting each enlarged set $k+1$ times in (5) gives
$$
 (k+1)C_{k+1}\le
 \sum_{|S|=k} f(S)\prod_{j\in S}s_j\sum_{i\notin S}s_i/t_i
 \le C_k.
$$
Therefore the alternating sum $\sum_k(-1)^k C_k$ is nonnegative by pairing consecutive even and odd terms. It equals the expectation of $\bigotimes_i(A_i-s_i B_i)$.

For (4) use $A_i=A,B_i=B,t_i=t$. By affinity,
$$
 A-tB=(1-t)\rho(c)^\Gamma,\qquad
 A-sB=(1-s)\rho(x)^\Gamma,\qquad s=(a-x)/(b-x).
$$
Section 2 supplies (5), and $0\le s\le t<1$. This proves Theorem 1. For $x=1/7$ the ratio $t/s$ lies strictly between 6 and 7, certified with rational enclosures in the accompanying code. The same argument works for any fixed Schmidt-rank cap with the corresponding one-site test.

**Limit of this deduction.** At uniform $t_i=t$, the scalar constraints (5) alone allow $f(\varnothing)=1$, $f(\{i\})=1/t$, and all higher $f=0$. The alternating sum is then $1-ns/t$. Thus improving the budget using only these scalar inequalities is impossible. No physical vector is asserted to realize these formal values.

## 5. Obstruction to a reversed-block certificate

Equation (1) is the $n=1$ condition in Eq. (6) of [Faisal, v2](https://arxiv.org/abs/2611.34921v2). That paper considers invertible $R$. We prove an obstruction to extending this condition to symmetric supports. In particular the algebra giving (1) from its Eq. (5) needs no inverse. If $K$ is the map with Choi matrix $Q$ in that test, then $K$ is completely copositive, $C-K$ is CP, and they imply $K(|z\rangle\langle u|)=C(|z\rangle\langle u|)$ and the adjoint equality by the zero-column condition there. Specifically the input columns contracted against $u$ vanish in the Choi difference, giving equality on all $|z\rangle\langle u|$ for the real canonical $u$ in that test. Applying $K$ to the transposed input blocks via the CP map $K$ composed with transpose gives the reversed block for $K$. Add $(C-K)(|z\rangle\langle z|)$ to its lower diagonal block.

Here is the proof of Theorem 2 directly from (1). Absorb the coefficient matrix of the pure input into the first local map, so $u$ is an unnormalized standard entangled vector. Form a matrix $A_i$ whose rows are output row $i$ of each Kraus operator of the first map, and similarly $B_j$ on the second side. Equivalently, without changing the input, if its coefficient matrix is $U_0$ then use $A_i U_0$ in place of $A_i$ in the definition of $T$ below. In the absorbed formulation arbitrary $z$ on the new space are mapped to allowed vectors on the old space.

Set $T_{ij}=A_i B_j^T$, a possibly rectangular matrix on the two Kraus labels. Thus $R_{ij,kl}=\operatorname{Tr}(T_{ij}T_{kl}^\dagger)$. Symmetric support implies $T_{ij}=T_{ji}$ by testing against each antisymmetric vector. For any $Z$ representing $z$, the upper right block has entries
$$
 C(|z\rangle\langle u|)_{ij,kl}
     =\operatorname{Tr}(A_i Z B_j^T T_{kl}^\dagger).
$$
Its range lies in the support of $R$, since in a PSD block a kernel vector of the first diagonal block paired with zero lies in the kernel of the entire block. Antisymmetric bras therefore annihilate this expression. Nondegeneracy of the trace pairing in $Z$ gives
$$
 B_j^T T_{kl}^\dagger A_i = B_i^T T_{kl}^\dagger A_j .
$$
Multiply on the left by $A_p$ and on the right by $B_q^T$. This gives
$$
 T_{pj}T_{kl}^\dagger T_{iq}=T_{pi}T_{kl}^\dagger T_{jq}. \tag{6}
$$
For fixed middle matrix the four outside indices are interchangeable. Symmetry within the two pairs and the middle swap in (6) generate the adjacent transpositions. In particular
$$
 X Z^\dagger Y=Y Z^\dagger X
 \quad\text{for all }X,Y,Z\in\operatorname{span}\{T_{ij}\}. \tag{7}
$$

For clarity, (7) implies a common two-sided diagonalization. The zero span is trivial. Choose a matrix $D$ of maximal rank in this span, take its singular vector bases, and use $DD^\dagger Y=YD^\dagger D$. Each $Y$ preserves the matched positive singular-value blocks, with a possible extra block between the nullspaces. The latter must vanish since otherwise $D+\epsilon Y$ has larger rank for small nonzero $\epsilon$. On a block of singular value $\sigma>0$ take $Z=D$ in (7) to obtain pairwise commutation there. Taking $X=D,Z=Y$ gives $Y^\dagger Y=YY^\dagger$ on that block. Commuting normal matrices have a common orthonormal eigenbasis. These rotations on the positive blocks make all $T_{ij}$ rectangular diagonal.

For a diagonal position $d$, let $s_{ij}$ be the corresponding entry of $T_{ij}$. If any entry $s_{kl}$ in this array is nonzero, (6) with that nonzero middle coefficient implies $s_{pj}s_{iq}=s_{pi}s_{jq}$ for all indices. By symmetry these are all the order-two minor identities. The matrix $(s_{ij})$ thus has rank at most one. Each position contributes a product-vector projector to the Gram sum for $R$, so $R$ is separable. This proves Theorem 2. The same obstruction applies to a block of copies of a symmetric-support state, since simultaneous swap fixes that grouped support and a separable power has separable one-copy marginals.

This argument requires support inside the symmetric space. Commutation of a density matrix with the swap is insufficient. In particular it poses no contradiction to the full-rank Werner certificates. A different all-copy argument, or a different family, would still be needed to determine the minimum rank.
