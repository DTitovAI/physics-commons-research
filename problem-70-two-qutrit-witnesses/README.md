# White noise on a four-dimensional subspace and two-eigenvalue witnesses for two qutrits

Partial results for OpenPhysics Problem 70. A state is absolutely PPT (APPT) if its partial transpose is positive after every global unitary conjugation. It is absolutely separable (AS) if every such conjugate is a mixture of product states. Throughout, both local spaces are complex and three-dimensional. All projections are orthogonal. The eigenbasis is unrestricted.

## 1. A sufficient amount of white noise for an arbitrary rank-four projector

Let $P$ have rank four. Then

$$
 \rho_p=pI_9/9+(1-p)P/4 \quad\text{is absolutely separable whenever}\quad
 \frac{3}{3+\sqrt2}\le p\le1.
$$

The lower endpoint is approximately $0.6796227590$. Theorem 7 of Arunachalam, Johnston and Russo gives $1-1/\sqrt{10}\simeq0.6837722340$ as a sufficient value for absolute separability and $9(10-\sqrt{17})/83\simeq0.6372536069$ as the exact APPT threshold. Their noisy unextendible-product-basis state has the same two eigenvalues, with multiplicities four and five. Global unitary conjugation runs through every rank-four projector. Our sufficient bound leaves an interval above the APPT threshold. The numerical comparison is with their explicit theorem. [Arunachalam, Johnston and Russo, Section 6.3](https://arxiv.org/abs/1405.5853)

Write $E=\operatorname{ran}P$. The five-dimensional space $E^\perp$ contains a unit product $a\otimes b$, since a completely entangled subspace in $3\otimes3$ has dimension at most four. Equivalently, a projective four-plane intersects the four-dimensional complex Segre variety in projective eight-space. The map $I\otimes\langle b|$ sends $E$ into $a^\perp$, so its kernel in $E$ has dimension at least two. Choose any two-plane $L$ in this kernel. Then $L\subset E\cap(\mathbb C^3\otimes b^\perp)$. Let $q=|a,b\rangle\langle a,b|$ and let $P_L$ project onto $L$. [Parthasarathy](https://arxiv.org/abs/quant-ph/0405077)

The positive operator
$$
 T=I-q+2P_L
$$
is separable. It is the sum of $I_{\mathbb C^3\otimes b^\perp}+2P_L$ and $I_{a^\perp}\otimes |b\rangle\langle b|$, with each identity understood on its stated support. The first summand lives on $3\otimes2$. For any unit vector $z$ on that slice, the partial transpose of $|z\rangle\langle z|$ has at most one negative eigenvalue, of magnitude at most $1/2$, by its Schmidt decomposition. Its trace against any orthogonal projection is therefore at least $-1/2$. Taking the projection $P_L$ proves positivity of the partial transpose of the first summand. PPT implies separability on $3\otimes2$. Both summands embed as separable operators on the original space. [Horodecki, Horodecki and Horodecki](https://arxiv.org/abs/quant-ph/9605038)

It suffices to treat $R=I+tP$ at $t=3/(2\sqrt2)$, because decreasing $t$ amounts to mixing with the identity. In $\rho_p$, $t=9(1-p)/(4p)$. Let $w=(4t-3)/12$ and $B=R-wT$. Here $0<w<1$. The mutually orthogonal sectors $L,E\ominus L,\operatorname{ran}q,E^\perp\ominus\operatorname{ran}q$ give the following eigenvalues of $B$, with their multiplicities in parentheses:

$$
 1+t-3w\ (2),\qquad 1+t-w\ (2),\qquad 1\ (1),\qquad 1-w\ (4).
$$

They are positive. In particular $1+t-3w=7/4$. Substitution gives
$$
 \operatorname{Tr}B=12,\qquad
 8\operatorname{Tr}(B^2)-(\operatorname{Tr}B)^2
   =\frac{32t^2-36}{3}=0 .
$$
Thus $B/12$ has purity $1/8$ and belongs to the closed Gurvits–Barnum separable ball in dimension nine. Since $R=B+wT$, $R$ is separable. The construction applies to every $E$, proving absolute separability. [Gurvits and Barnum](https://arxiv.org/abs/quant-ph/0204159)

For comparison, Tran's linear sufficient condition reduces to $t\le1$ on this particular ray. Its general absolute-separability theorem applies to many other spectra. [Tran, Theorem C](https://arxiv.org/abs/2611.01492)

## 2. Exactly what two-eigenvalue witnesses can detect after a global rotation

Write $\lambda_1\ge\cdots\ge\lambda_9\ge0$ for the eigenvalues of a trace-one state, and $s_r=\sum_{i=1}^r\lambda_i$. A Hermitian operator is block-positive if its expectation on every product vector is nonnegative. A negative expectation against such an operator certifies entanglement.

**Theorem.** Every global rotation of the state has nonnegative expectation against every block-positive operator with two distinct eigenvalues if and only if $s_3\le1/2$. In particular, every APPT state passes every such witness, regardless of the eigenvectors of the state or witness.

Every operator with two distinct eigenvalues is $\alpha I-\beta P_E$ with $\beta>0$, where $E$ is the eigenspace for the smaller eigenvalue. Write
$$
 \nu(E)=\max_{\|x\|=\|y\|=1}\langle x,y|P_E|x,y\rangle .
$$
Block positivity is exactly $\alpha\ge\beta\nu(E)$. The largest expectation of $P_E$ on the unitary orbit of the state is $s_{\dim E}$, by the maximum principle for sums of eigenvalues. The product-overlap interpretation of a projection is its $S(1)$ norm. [Johnston and Kribs](https://arxiv.org/abs/0909.3907)

The following lower bounds on $\nu(E)$ hold for every $E$ of the given dimension:

| $\dim E$ | 1 | 2 or 3 | 4 | 5 through 8 |
|---|---:|---:|---:|---:|
| Guaranteed $\nu(E)$ | $1/3$ | $1/2$ | $2/3$ | $1$ |

A unit vector has largest squared Schmidt coefficient at least the reciprocal of its Schmidt rank. Its squared overlap with a suitable product is that coefficient, and projection onto a subspace containing the vector can only increase the overlap. This proves the first bound. Represent bipartite vectors as three-by-three matrices. On any two-plane the determinant is a homogeneous cubic in two complex variables. It vanishes at some projective point, including the case where it vanishes identically. Thus a subspace of dimension at least two contains a nonzero vector of Schmidt rank at most two. The final column follows from the dimension bound for completely entangled subspaces.

For dimension four, use the two-plane $L\subset E$ on $3\otimes2$ from Section 1. Put $A=\operatorname{Tr}_2P_L$ and $D=\operatorname{Tr}_1P_L$. For a Haar unit vector $v$ in $L$, the mean local purity is
$$
 \mathbb E\,\operatorname{Tr}\big((\operatorname{Tr}_2 |v\rangle\langle v|)^2\big)
 = \frac{\operatorname{Tr}(A^2)+\operatorname{Tr}(D^2)}{6}
 \ \ge\ \frac{4/3+4/2}{6}=\frac59 .
$$
Indeed the mean of $(|v\rangle\langle v|)^{\otimes2}$ on the two-dimensional plane is $(I+F_L)/6$, where $F_L$ swaps the copies. Tracing against the swap on the first local factor gives the displayed identity. Both reductions have trace two and dimensions three and two, giving the inequality. Some $v$ attains at least this purity. Its two squared Schmidt coefficients are $u,1-u$, with $u\ge1/2$. From $u^2+(1-u)^2\ge5/9$ we get $u\ge2/3$.

If $s_3\le1/2$, then $s_3\ge\lambda_1+(1-\lambda_1)/4$, since $\lambda_2+\lambda_3$ is at least two eighths of the tail. Hence $s_1\le1/3$. Also $s_2\le s_3\le1/2$, and $s_4\le (4/3)s_3\le2/3$. Thus $s_r\le\nu(E)$ in every column and every witness has nonnegative expectation.

For the converse, the swap $F$ has eigenvalues $-1,+1$, a three-dimensional antisymmetric eigenspace, and product expectations $|\langle x,y\rangle|^2$. Rotate the state's top three eigenvectors into that eigenspace to obtain expectation $1-2s_3$. Finally, $F=3(|\Omega\rangle\langle\Omega|)^\Gamma$ for the normalized maximally entangled qutrit pair $\Omega$. APPT forces this swap expectation to be nonnegative after every global rotation. This proves the theorem.

**Limit of the test.** The spectrum $(1/3,1/12,\ldots,1/12)$ has $s_3=1/2$. For $\psi=(|00\rangle+|11\rangle)/\sqrt2$, the realization $(I+3|\psi\rangle\langle\psi|)/12$ has partial-transpose eigenvalue $-1/24$. Thus even some states with a negative partial transpose pass all the two-eigenvalue witnesses. An APPT entangled counterexample, if it exists on $3\otimes3$, needs a detecting witness with at least three distinct eigenvalues.

## Relationship to Problem 70 and verification

The previous submission imposes conjugate diagonal local symmetry. Section 1 here instead fixes only the two multiplicities of a state spectrum and treats every subspace orientation. Section 2 allows every state spectrum and restricts the number of eigenvalues of the detecting operator. The question whether all APPT states are separable remains open. [Earlier submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/428) · [Benchmark](https://openrsi.foundation/openrsi-physics/#task-frontier-appt-separability)

The Python/SymPy replay checks the spectral arithmetic, a finite exact second-moment identity, and the explicit negative partial-transpose example. Lean with Mathlib checks four supporting scalar lemmas. The dimension, separability and orbit arguments are given in the written proofs. [Exact replay](verify.py) · [Lean lemmas](Bounds.lean) · [Verification record](replay.json)
