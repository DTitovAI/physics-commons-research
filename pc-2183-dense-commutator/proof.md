# A spectral criterion for a self-adjoint canonical time operator on a dense domain

## 1. Statement

Let $H$ be self-adjoint on a separable infinite-dimensional complex Hilbert space $\mathcal H$ and let $\hbar>0$. Use the inner product linear in its first argument. We use precisely the commutator convention of [PC-2183](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2183).

**Theorem.** There exist a self-adjoint $T$ and a dense linear subspace $\mathcal D\subset\operatorname{Dom}(HT)\cap\operatorname{Dom}(TH)$ such that
$$
 (HT-TH)f=i\hbar f \qquad(f\in\mathcal D)                                      \tag{1}
$$
if and only if one of the following holds.

* The spectrum of $H$ is infinite.
* The spectrum is finite and at least three distinct eigenvalues have infinite multiplicity.

Equivalently, there are three disjoint Borel sets with spectral projections of infinite rank. In the affirmative cases one can take $\mathcal D$ to be a core for every positive integer power of $H$, with all its vectors of bounded spectral support. No covariance, domain invariance, or graph-core condition for $T$ is imposed.

The two roles of density will be handled separately. Canonical vectors make the domain of (1) dense. Auxiliary vectors make both shifted ranges of a skew-symmetric operator dense. The distinction is important for self-adjointness.

## 2. When two levels carry all but finitely many dimensions

Write $A=T/(i\hbar)$, so $A$ is skew-adjoint and $HAf-AHf=f$ on $\mathcal D$. Suppose $H$ has finite spectrum, with at most two eigenvalues of infinite multiplicity. In particular $H$ is bounded. Let $F$ be the sum of the other eigenspaces, which is finite-dimensional. The subspace $\mathcal D\cap F^\perp$ is dense in $F^\perp$. Indeed the projection of $\mathcal D$ onto $F$ is all of $F$. Lift a basis of $F$ to $\mathcal D$ to get a continuous linear right inverse, and use it to subtract the projections of an approximating sequence.

For $f\in\mathcal D$, skew symmetry on $f,Hf$ and $AHf=HAf-f$ give
$$
 \operatorname{Re}\langle Af,f\rangle=0,\qquad
 2\operatorname{Re}\langle Af,Hf\rangle=\|f\|^2,\qquad
 \operatorname{Re}\langle Af,H^2f\rangle=\langle f,Hf\rangle .                 \tag{2}
$$
For the last identity use $\operatorname{Re}\langle AHf,Hf\rangle=0$. No application of $A$ to $H^2f$ is used.

If $H$ is scalar on $F^\perp$, the first two identities are incompatible on any nonzero $f$ there. Otherwise let its two eigenvalues there be $a\ne b$. For $f\in\mathcal D\cap F^\perp$ substitute $H^2f=(a+b)Hf-abf$ into (2). Then
$$
 \langle f,Hf\rangle=\tfrac{a+b}{2}\|f\|^2.
$$
By density and boundedness this holds on $F^\perp$, including the $a$-eigenspace, a contradiction. This argument requires no invariance of $F^\perp$ under $A$.

## 3. Room for independent triples

Let $E$ be the spectral resolution of $H$ and put
$$
 \mathcal V=\bigcup_{m=1}^\infty E([-m,m])\mathcal H .
$$
This is a dense complex vector space preserved by $H$. If the spectrum is infinite, choose countably many pairwise disjoint bounded open intervals each meeting the spectrum. For instance use a sequence of spectral points tending monotonically to an accumulation point or escaping to infinity, and separate the points by intervals. Each projection is nonzero by the spectral theorem. Splitting these intervals into three infinite families and taking unions gives three disjoint Borel sets with infinite-rank projections. For finite spectrum the equivalence in §1 follows by counting eigenspaces.

**Perturbation lemma.** Under the three-set condition, for every finite-dimensional $S\subset\mathcal V$ and every $v\in\mathcal V$, one can choose $f\in\mathcal V$ arbitrarily close to $v$ with $f,Hf,H^2f$ linearly independent modulo $S$. The approximation may be made in the sum of the graph norms of any finite list of powers of $H$.

To see this, let $L=S+\operatorname{span}\{v,Hv,H^2v\}$. In each of the three disjoint spectral spaces pick a nonzero $w_j\in\mathcal V$ orthogonal to $L+HL+H^2L$. This is possible since the bounded spectral truncations are increasing with dense union in each space, hence of arbitrarily large rank. For $w=\sum_j w_j$, the vectors $w,Hw,H^2w$ are orthogonal to $L$. They are independent since the spectral measure of $w$ charges three disjoint sets and cannot be supported on the zero set of a nonzero polynomial of degree at most two. Now take $f=v+\epsilon w$ for sufficiently small nonzero $\epsilon$. Projection onto $L^\perp$ proves independence modulo $S$.

## 4. Finite extensions preserving the commutator

Construct a complex-linear skew-symmetric map $A$ in stages, starting from the zero domain. At a finite stage the domain $E_0$ is spanned by pairs $x_j,Hx_j$ and auxiliary singletons $y_j$. Its image lies in $\mathcal V$. Maintain
$$
 AHx_j=HAx_j-x_j,\qquad
 \{x_j,Hx_j,H^2x_j\}_j\ \cup\ \{y_j,Hy_j\}_j
 \text{ linearly independent}.                                                \tag{3}
$$
All vectors in (3) belong to $\mathcal V$. Write $S=E_0+HE_0$ for the span of this independent list.

**Adding a canonical pair.** Use §3 to choose $f$ near any requested $v\in\mathcal V$ with its triple independent modulo $S$. Seek $Af=g,\ AHf=Hg-f$. Skew symmetry against $z\in E_0$ requires
$$
 \langle g,z\rangle=-\langle f,Az\rangle,\qquad
 \langle g,Hz\rangle=\langle f,z\rangle-\langle Hf,Az\rangle.                    \tag{4}
$$
Impose (4) on the indicated basis of $E_0$. The only overlaps are the two prescriptions on each $Hx_j$. They agree since
$$
 -\langle f,AHx_j\rangle
 =\langle f,x_j\rangle-\langle Hf,Ax_j\rangle .
$$
There are no further dependencies by (3). In addition prescribe
$$
 \langle g,f\rangle=0,\qquad
 \langle g,Hf\rangle=\tfrac12\|f\|^2,\qquad
 \langle g,H^2 f\rangle=\langle f,Hf\rangle.                                   \tag{5}
$$
All prescriptions are compatible. The Gram matrix on the augmented list is invertible, so $g$ can be taken in its span in $\mathcal V$. Equation (4) gives skew symmetry with the old domain. Equation (5) gives zero real diagonal pairings for the two new inputs and
$\langle g,Hf\rangle+\langle f,Hg-f\rangle=0$. Thus this is a skew-symmetric extension on $E_0+\operatorname{span}\{f,Hf\}$ satisfying (3).

**Adding an auxiliary input.** Let $v\in\mathcal V$, $\sigma\in\{1,-1\}$ and $\epsilon>0$. We arrange that $(I+\sigma A)y$ is within $\epsilon$ of $v$. Relative to $E_0\oplus E_0^\perp$, write the current map on $E_0$ as the column $(B,C)^\top$, where $B^*=-B$. The bounded finite-rank operator
$$
 S_0=\begin{pmatrix}B&-C^*\\ C&0\end{pmatrix}
$$
extends it, has range in $\mathcal V$, and is skew-adjoint. Both $I+\sigma S_0$ are onto, since they are bounded below by one and their adjoints have zero kernel. Let $y_0=(I+\sigma S_0)^{-1}v\in\mathcal V$, using $y_0=v-\sigma S_0 y_0$. By §3 choose $y$ within $\epsilon/(1+\|S_0\|)$ of $y_0$ with $y,Hy$ independent modulo $S$. Extend $A$ just on $y$ by $Ay=S_0y$. This retains (3) and gives the required approximation. No assertion about the commutator on $y$ is needed.

## 5. Closure and domains

Choose a countable dense list in each $E([-m,m])\mathcal H$ and combine them into a sequence $v_n$ in which every listed vector recurs infinitely often. At round $n$ add a canonical pair for $f_n$ chosen so that
$$
 \sum_{j=0}^n\|H^j(f_n-v_n)\|<1/n.
$$
Then add one auxiliary input for each sign, with target $v_n$ and tolerance $1/n$, using the updated map at every step. All stages are finite. Let $A_0$ be the union of these maps, and $\mathcal D=\operatorname{span}\{f_n:n\ge1\}$. For each fixed $j$, the graph closure of $\mathcal D$ for $H^j$ contains every listed vector, hence every bounded spectral subspace by boundedness there. Spectral truncations approximate every vector in $\operatorname{Dom}(H^j)$ in graph norm. In particular $\mathcal D$ is dense.

The densely defined skew-symmetric $A_0$ is closable since its adjoint extends $-A_0$. Its closure $A$ is skew-symmetric. Both $I\pm A$ have dense range by the auxiliary stages. The identity
$$
 \|(I\pm A)y\|^2=\|y\|^2+\|Ay\|^2
$$
and closedness make these ranges closed, hence equal to $\mathcal H$. For $z\in\operatorname{Dom}(A^*)$, take $y\in\operatorname{Dom}(A)$ solving $(I-A)y=(I+A^*)z$. Then $(I+A^*)(z-y)=0$ since $A^*y=-Ay$. Its kernel is orthogonal to the range of $I+A$, hence zero. This gives $z=y$ and $A^*=-A$.

Finally take $T=i\hbar A$. It is self-adjoint. On $\mathcal D$, both $f,Hf$ remain in the domain of $A$ and $Af\in\mathcal V\subset\operatorname{Dom}(H)$. The finite-stage identity passes unchanged to give (1). This proves the theorem.

## 6. Interpretation and comparison

The criterion includes pure point spectra with arbitrarily varying multiplicity and arbitrarily small gaps, bounded infinite spectra, nonzero singular continuous parts, and mixtures. The construction allows very large interpolants. It gives neither a bound on $T$ nor a Weyl relation. For bounded $H$ there is a direct reason the canonical domain cannot also be a core for $T$. If it were, closedness would extend $HT-TH=i\hbar I$ to $\operatorname{Dom}(T)$ with $H$ preserving that domain. Differentiating $e^{isT}He^{-isT}$ on it would give $H+s\hbar I$ after integration, contradicting boundedness of the unitary orbit.

[Busch, §3.1](https://arxiv.org/abs/quant-ph/0105049) distinguishes the canonical question from covariance and discusses the lack of a general decision method. [Galapon](https://arxiv.org/abs/quant-ph/0111061) constructs characteristic operators under discrete spectral hypotheses, also examined as clocks by [Farrales and Galapon](https://arxiv.org/abs/2409.03364). [Arai, Theorem 2.10](https://web.ma.utexas.edu/mp_arc/c/08/08-154.pdf) uses a prescribed CCR-domain and inclusion of specified eigenvectors in the time-operator domain. Those requirements are absent here. [Hiroshima and Teranishi](https://www2.math.kyushu-u.ac.jp/~hiroshima/LMP25.pdf) treat unbounded time operators for discrete spectra. Section 4 instead chooses the commutator domain along with the operator. Reversing the commutator convention changes the sign of $T$.
