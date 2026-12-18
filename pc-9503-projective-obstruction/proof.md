# A seven-outcome obstruction to semidefinite representation of projective simulability

Denis Titov · Independent researcher · PC-9503

## 1. Results

Let $C(d,n)$ be the convex hull of $n$-labelled projective measurements on $\mathbb C^d$, with arbitrary ranks including zero. The projectors are orthogonal and sum to the identity. These sets are compact, since their generating sets are compact and the dimension is finite. A spectrahedral shadow is an affine image of the solution set of a finite affine positive-semidefinite constraint. Linear equalities are allowed. Complex Hermitian constraints can be written as real symmetric ones by realification.

**Theorem 1.** $C(60,7)$ is not a spectrahedral shadow. The same holds for $d\ge60,\ n\ge7$.

Thus the answer to [PC-9503](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9503) is negative. This is an obstruction at a fixed size, irrespective of the number of auxiliary variables or the size of the proposed finite matrix. It does not assert undecidability or rule out convergent hierarchies.

**Theorem 2.** For every integer $k\ge2$ the finite hierarchy of [Brinster et al., Eqs. (18)–(21)](https://arxiv.org/abs/2511.04446) has an input of size $(60,7)$ feasible at visibility one at level $k$, with true critical visibility strictly less than one. Sections 5–7 give direct formulas for the input and feasibility witness, including $k=60$. This disproves their Conjecture 4 as stated for general POVMs. The inputs can depend on $k$.

For the implication from Theorem 1 alone, imposing visibility one makes those equations affine in the input and lifted variables. Every simulable POVM is feasible there by taking tensor powers of each projective tuple and averaging. Exactness at a common finite level would give a forbidden representation. We also give a direct construction so this implication need not be used for Theorem 2.

## 2. Programming quadratic constraints by pairwise orthogonality

Let $V$ be a complex Hilbert space of dimension $b$. Let $B_{ij}$ be bounded operators on $V$ for $1\le i<j\le l$. They need not be Hermitian. Put $B_{0j}=I$ for $1\le j\le l$. Choose a small positive $\gamma$ and isometries $T_i:V\to H$ for $i=0,\ldots,l$, where $H$ has dimension $(l+1)b$, satisfying
$$
T_i^*T_j=\gamma B_{ij}\qquad(i<j).                                      \tag{1}
$$
Indeed the block Gram matrix $G$ with $I$ on the diagonal, these entries above the diagonal and their adjoints below is positive definite if $\gamma l\max_{i<j}\|B_{ij}\|<1$. This follows by bounding each cross term with $2\|v_i\|\|v_j\|\le\|v_i\|^2+\|v_j\|^2$. Take the block columns of $G^{1/2}$. Write $Q_i=T_iT_i^*$.

Use $l+2$ outcomes, numbered $0,1,\ldots,l,*$. The last has no support constraint. On a tuple $M$ impose the following affine equations, in order:
$$
\begin{aligned}
\operatorname{Tr}((I-Q_i)M_i)&=0 &&(0\le i\le l),\\
\operatorname{Tr} M_0+\operatorname{Tr} M_j&=b &&(1\le j\le l).
\end{aligned}                                                            \tag{2}
$$
In a convex decomposition into projective tuples, every term with positive weight obeys the first line since the traces are nonnegative. Thus its $i$-th projector has range $T_i S_i$ with $S_i\subset V$. Orthogonality with the central range and (1) imply $S_j\subset S_0^\perp$ for each $j>0$. The sum of these two ranks is at most $b$. Equality after mixing forces equality in every term, for each $j$. Thus
$$
S_j=S_0^\perp=:S\quad (1\le j\le l),\qquad
\langle x,B_{ij}y\rangle=0\quad(x,y\in S,\ 1\le i<j\le l).                \tag{3}
$$
Conversely every such $S$ gives a projective tuple with the specified ranges and the orthogonal complement of their sum on label $*$. No nonzero rank was imposed on a convex combination by fiat. These rank statements have been derived for its generating tuples.

In particular, if the common diagonal zero set of $\langle x,B_{ij}x\rangle$ contains no complex plane through zero, $\dim S\le1$. Intersect further with
$$
\operatorname{Tr} M_1=1.                                                \tag{4}
$$
Again all positive-weight terms must saturate. On a complex line the diagonal conditions imply all of (3) by sesquilinearity. Hence the image of this slice under $M\mapsto T_1^*M_1T_1$ is exactly
$$
\operatorname{conv}\{xx^*:\|x\|=1,\ x^*B_{ij}x=0\ (1\le i<j\le l)\}.     \tag{5}
$$
This observation allows several simultaneous complex quadratic equations, one per pair of leaves, with a single unused range to complete the measurement.

## 3. Ten tests selecting a real Veronese image

Take $b=10,l=5$. Give $V=\operatorname{Sym}_4(\mathbb C)$ the Frobenius inner product, linear in the second argument. The symmetry is $X^\top=X$. Assign the ten pairs of leaves bijectively in lexicographic order to the ten upper-triangular positions $(a,b')$, $1\le a\le b'\le4$. Define the blocks by
$$
\langle X,B_{ij}Y\rangle =
\left[\frac{X^*Y+(X^*Y)^\top}{2}
          -\overline{\operatorname{Tr}X}\,Y\right]_{a b'}.              \tag{6}
$$
The transpose in the first term is ordinary transpose, with no conjugation of the product. Each form is sesquilinear. Its operator norm is at most $1+2=3$ by column Cauchy–Schwarz and $|\operatorname{Tr}X|\le2\|X\|_F$. Use $\gamma=1/32$ in (1), so $G\succeq (17/32) I$.

For a common zero $X$, let $t=\operatorname{Tr}X$. The upper triangle suffices since both sides are symmetric. We obtain
$$
\operatorname{Re}(X^*X)=\bar t X,\qquad \|X\|_F^2=|t|^2,                 \tag{7}
$$
where the real part is entrywise and the second equation follows by trace. Thus $t=0$ forces $X=0$. Otherwise $Y=X/t$ is real because $\bar t X=|t|^2Y$ is real. It is symmetric and satisfies $Y^2=Y,\ \operatorname{Tr}Y=1$, so $Y=u u^\top$ for a real unit vector $u\in\mathbb R^4$. All such $X=t u u^\top$ work. The trace functional is injective on any complex linear subspace of zeros, so it has dimension at most one. In particular, the use of complex measurement spaces creates no additional solutions.

Let $w(u)$ denote the coordinate vector of $uu^\top$ in the real orthonormal symmetric basis with entries $u_i^2$ and $\sqrt 2 u_i u_j$ for $i<j$. Its norm is $u^\top u$. The image (5) is
$$
K=\operatorname{conv}\{w(u)w(u)^\top:\ u\in\mathbb R^4,\ u^\top u=1\}.
                                                                           \tag{8}
$$
The ranks in each generating tuple are $9,1,1,1,1,1,46$, adding to 60. The last label is essential to this particular implementation.

## 4. No finite lift

Every monomial of degree four is a product of two degree-two monomials. Reading entries of (8), with inverse basis factors, maps $K$ linearly onto the convex hull of the vectors of degree-four monomials on the unit sphere. Call this compact body $D_4$. Its cone consists of all finite nonnegative combinations of quartic evaluation vectors on $\mathbb R^4$, by homogeneity.

We give the precise reduction to [Scheiderer, Spectrahedral shadows, Corollary 4.24 and the proof of 4.25](https://arxiv.org/abs/1612.07048). If $D_4$ were a spectrahedral shadow then so would be its cone. Indeed, write a lift as $A_0+L(z)+B(y)\succeq0$ with projected coordinate $z$ and homogenize to $\lambda A_0+L(z)+B(y)\succeq0,\ \lambda\ge0$. At $\lambda=0$ the projection adds only zero, since any other projected direction would give an unbounded ray in the nonempty compact $D_4$.

Slice this cone at the coordinate $u_4^4=1$, meaning the aggregate fourth power equals one. Delete that coordinate. The resulting set is the **closed** convex hull of the nonconstant monomials of degree at most four on $\mathbb R^3$. Indeed evaluation at $(x,1)$ gives the inhomogeneous monomial vector. Every summand with fourth coordinate nonzero is a positive multiple of such an evaluation, and summands with fourth coordinate zero are limits obtained by replacing it by a small nonzero value and renormalizing the total fourth power. The cone is closed because the linear form corresponding to $(\sum_i u_i^2)^2$ is identically one on the compact base. The slice and deletion of a fixed coordinate preserve closedness here. Corollary 4.24 rules out a spectrahedral shadow for precisely this inhomogeneous hull.

Affine sections and linear images of spectrahedral shadows are spectrahedral shadows. Applying this to (2), (4), (5) and (8) proves Theorem 1 at $(60,7)$. For larger dimensions put the first six constrained ranges inside a fixed 60-space, keep the unrestricted last label, and set any extra effects to zero. Every positive-weight projective tuple then has its first six ranges in the fixed space and acts as the last label on its orthogonal complement. Compression and extension give exactly the smaller problem. Equivalently one may use (1) directly in the enlarged space.

## 5. A positive truncated functional with a negative quartic test

We now construct the level-dependent counterexamples without invoking the non-lift theorem. Use the classical Choi–Lam quartic (see [Eq. (1.3) here](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/on-odd-powers-of-nonnegative-polynomials-that-are-not-sums-of-squares/7C4BAF1C7EBA17DE741C36DB40691412))
$$
Q(x,y,z,t)=t^4+x^2y^2+y^2z^2+z^2x^2-4xyzt.
$$
It is nonnegative by the arithmetic-geometric mean inequality. Write $f=Q(x,y,z,1)$.

Fix $k\ge2$, put $D=4k$, $N=(D+1)^3$, let $B$ be the least power of four at least $(128N)^2$, and set $\epsilon=B^{-(D+7)}$. Write $a=(x,y,z)$. Define a real functional $L$ on polynomials through degree $2D$ by its moments. Up to degree four use
$$
L(1)=1,\quad L(x^2)=2,\quad L(x^4)=16,\quad
L(x^2y^2)=1,\quad L(xyz)=5/4,                                          \tag{9}
$$
including permutations, with all unspecified entries zero. In degrees $5$ through $2D$ use zero unless every exponent is even, in which case set
$$
L(a^{2\alpha})=B^{\phi(\alpha)},\qquad
\phi(\alpha)=2\|\alpha\|_2^2+5|\alpha|-18,\qquad
|\alpha|=\alpha_1+\alpha_2+\alpha_3.                                   \tag{10}
$$

**Positivity.** $L(f)=-1$, but $L(|g|^2)\ge0$ for all complex polynomials $g$ of degree at most $D$, using complex-linear extension. Indeed the moment matrix through monomial degree two has one block on $1,x^2,y^2,z^2$ with first row $(1,2,2,2)$ and lower principal block with diagonal 16 and off-diagonals 1. The other three blocks, on $x,yz$ and cyclic permutations, have diagonal $2,1$ and off-diagonal $5/4$. Each block strictly dominates $I/8$, by the Schur complement.

Scale each higher monomial row and column indexed by $\alpha$ by $B^{-\phi(\alpha)/2}$, leaving the low block unchanged. High diagonal entries become one. For distinct indices with at least one high index and total degree at least five, a nonzero entry after scaling is bounded by
$$
B^{\phi((\alpha+\beta)/2)-(\phi(\alpha)+\phi(\beta))/2}
=B^{-\|\alpha-\beta\|_2^2/2}\le B^{-1/2}.
$$
Indeed $\phi\le0$ on the low indices, so omitting their scaling can only reduce the magnitude. Mixed entries with total degree at most four are bounded by $16B^{-3/2}\le B^{-1/2}$ because $\phi\ge3$ on high indices. The perturbation from the direct sum of the low block and an identity therefore has maximum absolute row sum at most $N B^{-1/2}\le1/128$. This proves the claimed positivity by congruence.

**Weighted sign.** Put $r=x^2+y^2+z^2$. The sign survives the weight that will occur in a marginal:
$$
L((1+\epsilon^2 r)^{D-2} f)<0.                                          \tag{11}
$$
For $1\le j\le D-2$ every moment entering $r^j f$ has magnitude at most $B^{2j^2+13j}$ by (9)–(10) and $|\alpha|\le j+2$. The sum of absolute coefficients is at most $8\cdot3^j$. After including $\epsilon^{2j}$ the exponent of $B$ is at most $-5j$. Consequently the deviation from $-1$ is at most $8\sum_{j\ge1}(3D/B^5)^j<1/2$.

## 6. Input and lift at the prescribed level

Set $u=(\epsilon x,\epsilon y,\epsilon z,1)$, $w=w(u)$, $s=w^\top w=(1+\epsilon^2 r)^2$. Define homogeneous degree-four matrices in the four entries of $u$, specialized as above:
$$
\begin{aligned}
A_0&=T_0(sI-ww^\top)T_0^*,\\
A_j&=T_jww^\top T_j^*\quad(1\le j\le5),\\
A_*&=sI_H-\sum_{i=0}^5 A_i.
\end{aligned}                                                            \tag{12}
$$
For real arguments these are $s$ times the projectors of Section 3. Hence polynomially $A_i A_j=0$ for $i\ne j$ and $A_i^2=s A_i$. Define, entrywise,
$$
Z=L(s^{2k})>0,\quad
M_i=\frac{L(s^{2k-1} A_i)}{Z},\qquad
R_{i_1\ldots i_k}=
\frac{L(s^k A_{i_1}\otimes A_{i_2}\otimes\cdots\otimes A_{i_k})}{Z}.        \tag{13}
$$
In the last expression $s^k$ multiplies the whole tensor product. All degrees are at most $8k=2D$. Positivity of $Z$ follows from the strict moment bound applied to the nonzero polynomial $s^k$.

For each word put $C=A_{i_1}\otimes\cdots\otimes A_{i_k}$. It has degree at most $4k=D$ and $C^*C=s^k C$. Thus the lifted matrix is $L(C^*C)/Z\succeq0$, by applying the positive-square property to the entries of $C v$ for any constant vector $v$. Summing all labels except position $j$ gives the identity on the other factors and $M_{i_j}$ at $j$, since $\sum_i A_i=sI_H$. In particular the $M_i$ are positive and sum to the identity. Every required partial-trace-of-swap expression vanishes: tracing one of the two swapped factors multiplies two orthogonal components in one order or the other for distinct labels. This holds pointwise before applying $L$. These are precisely the constraints at visibility one in (18)–(21) of the cited paper. No tensor of size $60^k$ has to be stored to specify this certificate.

## 7. Why the input is outside the convex hull

Equations (2) and (4) hold for $M$ by linearity from (12)–(13), including the normalization $Z$. Were $M$ simulable, its compression would belong to $K$. For a real quartic $F$ choose a real linear functional $\Lambda_F$ on Hermitian matrices with
$\Lambda_F(w(v)w(v)^\top)=F(v)$ for all real $v$, by the monomial reading in Section 4. Take
$$
F(v)=Q(v_1/\epsilon,v_2/\epsilon,v_3/\epsilon,v_4).
$$
This is nonnegative everywhere, so $\Lambda_F$ is nonnegative on $K$. But
$$
\Lambda_F(T_1^*M_1 T_1)=
\frac{L(s^{2k-1} f)}{Z}
=\frac{L((1+\epsilon^2 r)^{D-2} f)}{Z}<0
$$
by (11). Thus $M\notin C(60,7)$, and by compactness and continuity its critical visibility is strictly below one. The lifted feasibility at one proves Theorem 2.

For the particular conjectured level $k=60$ these instructions mean $D=240$, $B=2^{62}$, $\epsilon=2^{-15314}$. The large exponents are exact. Rounding this input to machine precision can erase the separation. The construction refutes uniform finite convergence, even at fixed dimension and outcome count. It leaves intact results concerning feasibility at **every** level for a single fixed input.
