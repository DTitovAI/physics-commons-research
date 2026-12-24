# A five-outcome gap for projective simulability in dimension 18

## 1. Statement, scope and predecessor

For **every prescribed finite level** $k\ge 2$ we construct a rational five-outcome POVM $M^{(k)}$ on $\mathbb C^{18}$ with
$$
 H_k(M^{(k)})=1>t(M^{(k)}).
$$
In particular take $k=d=18$. This answers [PC-10977](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10977) negatively for the original hierarchy in [Brinster et al., Eqs. (18)–(21) and (36) in the arXiv text](https://arxiv.org/pdf/2511.04446). The example may change with the level. This is consistent with completeness in the limit for a fixed input as discussed in [Li et al., Appendix B](https://arxiv.org/pdf/2606.06204).

**Prior result.** [Titov, Physics Commons #2894, PC-9503](https://github.com/OpenRSI-Foundation/physics-commons/issues/2894), [pinned proof, Theorem 2](https://github.com/DTitovAI/physics-commons-research/blob/78a4b4f2cea0639be135958d4938c5a9c7340966/pc-9503-projective-obstruction/proof.md), already gives this negative answer at $(60,7)$. We use its support and trace argument, truncated positive functional and tensor construction. The improvement here is $(18,5)$. Two complex equations on six coordinates suffice because the separator is valid on entire subspaces. A dual embedding uses no further ambient dimensions. It introduces an additional denominator, controlled explicitly below. We make no claim of minimality or of a new nonrepresentability theorem for arbitrary semidefinite lifts at the smaller size.

Write $\mathcal P$ for the convex hull of all five-labelled orthogonal projective resolutions of the identity, allowing arbitrary ranks and zero projectors. The number $t(M)$ is the maximum $t\in[0,1]$ for which $tM_i+(1-t)\operatorname{Tr}(M_i)I/18$ belongs as a tuple to $\mathcal P$. We exhibit the hierarchy variables at $t=1$ and exclude membership in $\mathcal P$.

## 2. A restriction valid for every hidden projective tuple

Write $V=\mathbb C^6$ with coordinates $(a,b,c,d,e,f)$, using $d$ here only as a coordinate. The inner product is conjugate-linear in the first argument. Use three coordinate blocks of $V$ in $H=\mathbb C^{18}$ and denote their standard basis vectors by $e_{j,u}$ for $j=1,2,3$ and coordinate $u$. Start with the three standard isometric embeddings $T_j$. Keep $T_1$ fixed and replace exactly four columns as follows.
$$
\begin{array}{ll}
 T_2 e_c=(3e_{1,b}+4e_{2,c})/5,&
 T_2 e_f=(-3e_{1,e}+4e_{2,f})/5,\\
 T_3 e_d=(3e_{1,f}+4e_{3,d})/5,&
 T_3 e_e=(-3e_{1,a}+4e_{3,e})/5 .
\end{array}
$$
Each $T_j$ remains isometric and $T_2^*T_3=0$. For $v=(a,b,c,d,e,f)$ the two remaining cross inner products, multiplied by $5/3$, are
$$
 \bar b c-\bar e f,\qquad \bar f d-\bar a e . \tag{1}
$$
If both vanish, $|bc|=|ef|$ and $|df|=|ae|$. Hence $|df|^2=|df||ae|=|abcd|$, even at zero coordinates. For every $\epsilon>0$ the Hermitian form
$$
 \Lambda_\epsilon(v)=\epsilon^{-4}(|a|^2+|b|^2+|c|^2)+|d|^2
              -4\epsilon^{-3}\Re(\bar d f) \tag{2}
$$
is nonnegative on these vectors, by the arithmetic-geometric mean inequality. Let $\ell_\epsilon$ be its associated real linear functional on Hermitian matrices, so $\ell_\epsilon(vv^*)=\Lambda_\epsilon(v)$.

Put $T=[T_1\ T_2\ T_3]$, $E=(I,I,I)^\top$ in block notation and
$$
 R=(T^*)^{-1}E,\qquad C=(R^*R)^{-1},\qquad Q=RCR^* .
$$
The columns of $T$ are independent by the nonzero diagonal blocks. In particular $R^*T_j=I$ and $Q$ is the orthogonal projection onto $\operatorname{ran}R$. The Gram matrix $T^*T$ has four separate two-by-two blocks with diagonal 1 and off-diagonal $\pm 3/5$, plus singletons. Thus
$$
 \tfrac25 I\preceq T^*T\preceq\tfrac85 I,\qquad
 \tfrac{2}{15}I\preceq C\preceq\tfrac{8}{15} I, \tag{3}
$$
using $C^{-1}=E^*(T^*T)^{-1}E$ and $E^*E=3I$.

Consider any $M\in\mathcal P$ obeying
$$
 \operatorname{ran} M_0\subseteq\operatorname{ran}R,\qquad
 \operatorname{ran} M_j\subseteq\operatorname{ran}T_j,\qquad
 \operatorname{Tr} M_0+\operatorname{Tr} M_j=6 \quad(1\le j\le3). \tag{4}
$$
Label $*$ has no support restriction. Every positive-weight projective tuple in a simulation obeys the support restrictions since its forbidden diagonal expectations are nonnegative and average to zero. Its first four ranges are $RW$ and $T_j S_j$ for subspaces of $V$. Orthogonality gives $S_j\subseteq W^\perp$. Therefore the two ranks in each trace equality sum to at most six, and equality in the mean forces equality in every term. All $S_j=W^\perp$ coincide. For **each** unit vector in that subspace, orthogonality between leaves forces (1) to vanish. Summing (2) over an orthonormal basis and taking the convex combination proves the necessary inequality
$$
 \ell_\epsilon(T_1^* M_1 T_1)\ \ge\ 0. \tag{5}
$$
This does not require $W^\perp$ to be a line.

## 3. Polynomial projectors with a common denominator

For real $x,y,z$ put $X=\epsilon x,\ Y=\epsilon y,\ Z=\epsilon z$ and
$$
 v=(XY,YZ,ZX,1,Z,XYZ)^\top,\quad
 s=v^*v,\quad c_0=e_d^*Ce_d,\quad h=v^*Cv/c_0,\quad p=sh.
$$
Both equations in (1) hold. Define
$$
 P_j=T_jvv^*T_j^*/s,\qquad
 P_0=Q-\frac{RCvv^*CR^*}{v^*Cv},\qquad
 P_*=I-P_0-\sum_{j=1}^3P_j.
$$
The vector $RCv$ has squared norm $v^*Cv$ and inner product $(RCv)^*Ru=v^*u$. Thus $P_0$ projects onto $R(v^\perp)$. The other three ranges are orthogonal to it by $R^*T_j=I$, and mutually orthogonal by (1) and $T_2^*T_3=0$. This is a projective measurement of ranks $5,1,1,1,10$ satisfying (4). The matrices $A_i=pP_i$ are polynomials of degree at most 12 with rational coefficients if $\epsilon$ is rational. They satisfy
$$
 \sum_i A_i=pI,\qquad A_i A_j=\delta_{ij}p A_i,\qquad T_1^*A_1T_1=h vv^* . \tag{6}
$$
The separator on $v$ is the dehomogenized [Choi–Lam quartic, Eq. (1.3)](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/on-odd-powers-of-nonnegative-polynomials-that-are-not-sums-of-squares/7C4BAF1C7EBA17DE741C36DB40691412)
$$
 f_0(x,y,z)=1+x^2y^2+y^2z^2+z^2x^2-4xyz .
$$

## 4. A finite, explicit functional

Use $D=12k$, $N=(D+1)^3$, the least power of four $B\ge(128N)^2$, and $\epsilon=B^{-(2D+12)}$. This fixes every parameter. Define the complex-linear functional $L$ through degree $2D$ by the moment rule from [#2894, §5](https://github.com/DTitovAI/physics-commons-research/blob/78a4b4f2cea0639be135958d4938c5a9c7340966/pc-9503-projective-obstruction/proof.md), now with the indicated $D$. Up to total degree four its nonzero moments, including permutations, are
$$
 L(1)=1,\quad L(x^2)=2,\quad L(x^4)=16,\quad
 L(x^2y^2)=1,\quad L(xyz)=5/4 .
$$
Above degree four, use zero unless every exponent is even. For $u=(x,y,z)$ set
$$
 L(u^{2\alpha})=B^{\phi(\alpha)},\qquad
 \phi(\alpha)=2\|\alpha\|_2^2+5|\alpha|-18 ,
$$
where $|\alpha|$ denotes total degree. Thus $L(f_0)=-1$.

**Strict positivity on squares of degree at most $D$ in the base polynomial.** In the moment matrix indexed by monomials of degree at most $D$, the block through degree two is the direct sum of a block on $1,x^2,y^2,z^2$ with first row $(1,2,2,2)$ and lower block $15I+\mathbf 1\mathbf 1^\top$, and three blocks on $x,yz$ and cyclic permutations with diagonal $2,1$ and off-diagonal $5/4$. Each strictly dominates $I/8$ by Schur complements.

Rescale rows and columns of degree at least three by $B^{-\phi(\alpha)/2}$. Their diagonal becomes one. Every off-diagonal involving such a row has magnitude at most $B^{-1/2}$. Indeed for total degree at least five, if nonzero, the scaled exponent is at most
$$
 \phi((\alpha+\beta)/2)-(\phi(\alpha)+\phi(\beta))/2
   =-\|\alpha-\beta\|_2^2/2 .
$$
Leaving low indices unscaled can only lower the bound, since $\phi\le0$ there. For lower total degree use $16B^{-3/2}\le B^{-1/2}$, since high indices have $\phi\ge3$. The perturbation from the direct sum of the low block and an identity has maximum absolute row sum at most $N B^{-1/2}\le1/128$. This proves $L(|g|^2)>0$ for nonzero complex $g$ of degree at most $D$.

**Sign after clearing both denominators.** We need
$$
 L(p^{2k-1}h f_0)=L(s^{2k-1}h^{2k} f_0)<0. \tag{7}
$$
Viewed in $X,Y,Z$, both $s,h$ have constant term 1. Their sums of absolute coefficients are at most 6 and $36\cdot4=144$ by (3). Write $s^{2k-1}h^{2k}=1+\sum_{\alpha\ne0}a_\alpha\epsilon^{|\alpha|}u^\alpha$. The coefficient sum for the nonconstant terms is at most $864^{2k}$. For $j=|\alpha|\ge1$ every monomial in $u^\alpha f_0$ has degree at most $j+4$, and at most $24k-2\le2D$ for the terms used. Its moment has magnitude at most $B^{j(D+7)}$. For the high moments this follows from
$$
 2((j+4)/2)^2+5(j+4)/2-18=j^2/2+13j/2\le j(D+7).
$$
The low moments satisfy the same bound. The absolute correction to $L(f_0)$ is at most $8\cdot864^{2k}B^{-(D+5)}<1/2$, proving (7). All bounds hold for $k\ge2$.

## 5. The input and all constraints of the relaxation

Set $\mathcal Z=L(p^{2k})>0$ by strict positivity applied to $p^k$, whose constant term is one. Define by entrywise application of $L$
$$
 M_i=\frac{L(p^{2k-1}A_i)}{\mathcal Z},\qquad
 R_{i_1\ldots i_k}=\frac{L(p^k A_{i_1}\otimes\cdots\otimes A_{i_k})}{\mathcal Z}. \tag{8}
$$
Here $p^k$ multiplies the entire tensor product. The subscripted operators $R_{i_1\ldots i_k}$ are the hierarchy variables, separate from the embedding $R$. For each word let $W=A_{i_1}\otimes\cdots\otimes A_{i_k}$. It has degree at most $12k=D$ and $W^*W=p^k W$ by (6). For any constant vector $\xi$, applying $L$ to $\|W\xi\|^2$ yields a nonnegative number. All lifted variables are therefore positive semidefinite.

Summing all labels except any one position gives the identity in the other positions and $M_i$ in that position by (6). Thus $M$ is a POVM. For any two positions carrying distinct labels, tracing one of them after swapping multiplies their factors in one order or the other. Both products vanish by (6), proving the full operator constraint before averaging. This gives feasibility at visibility one at the requested level, so $H_k(M)=1$.

The support and trace equalities (4) hold by linearity, since $p^{2k-1}A_i=p^{2k}P_i$ pointwise. Yet (6)–(8) give
$$
 \ell_\epsilon(T_1^*M_1T_1)=L(p^{2k-1}h f_0)/\mathcal Z<0 .
$$
This contradicts (5) for every possible projective simulation. The projective tuples form a compact set, hence their convex hull is compact in finite dimensions. Visibility zero is simulable by mixtures of deterministic outputs. Continuity in $t$ now gives $t(M)<1$.

For the single counterexample asked for in PC-10977, equations (1)–(8) with $k=18$ specify rational entries by finite operations. Neither an optimizer nor a floating-point separation is needed.

## 6. Extensions and quantifiers

For any $d'\ge18$, extend the first four projectors by zero and give the entire added space to $P_*$. Apply the same formulas and functional at the chosen level. The lift still works. In any simulation the first four ranges must remain inside the original space by positivity, so the obstruction persists. Extra zero outcomes are harmless. Taking $k=d'$ gives counterexamples in every such dimension and with any number of outcomes at least five.

At a fixed level one can even require all effects to be positive definite. Mix the example with the uniform trivial POVM by a sufficiently small positive rational fraction. The latter has a lift at visibility one by mixing deterministic projective tuples. Feasibility at visibility one is convex in the input, and the exterior of the compact simulable set is open. The explicit example (8) needs no such perturbation. No common failing input for infinitely many levels is asserted.
