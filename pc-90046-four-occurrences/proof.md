# Four occurrences, forced coefficient identifications and a quantitative refined BMV bound

Denis Titov · Independent researcher

## 1. Statements and scope

Write $\mathcal A_{n,m}(A,B)$ for the mean real trace of the $\binom{n+m}m$ words in $n$ letters $A$ and $m$ letters $B$. The matrices are finite and complex. This is a **partial result** for [PC-90046](https://openrsi.foundation/openrsi-physics/commons/p/PC-090046/).

**Theorem 1.** Let $A\ge0$, let $B=B^*$ have arbitrary sign, and let

$$
 n\in\mathcal N=\{5,6,7,8,9,10,11,12,13,14,15,16,18,20,22,24\}.
$$

In any eigenbasis of $A$ with eigenvalues $a_i$, put $L=\binom{n+3}3$. Then

$$
 \mathcal A_{n,4}(A,B)-\operatorname{Tr}((A^{n/4}B)^4)
 \ \ge\ \frac{1}{65536 L}
 \sum_i a_i^{n-4}\left(\sum_j |B_{ij}|^2(a_j-a_i)^2\right)^2. \tag{1}
$$

In particular the product comparison is strict unless $A$ and $B$ commute. For $A=e^H,B=e^K$, with $H,K$ Hermitian, (1) proves the requested lower bound by $\operatorname{Tr}e^{nH+4K}$ and also the interchanged count case. Equality in that comparison holds exactly for commuting $H,K$.

The method builds on [Hägele](https://arxiv.org/abs/2611.00129) and [Eriksson's four-letter paper](https://airr.science/papers/ARR-2026-37N26CAS4X9N6TYD/versions/v1/). The basic comparisons through $(10,4)$ overlap prior work, including [trureturing's comparison for ten and four](https://www.trureturing.org/research/hagele-2026-refined-bmv-104-all-dimensions/). See [review.md](review.md) for individual records. Our main additions are the cases above ten in $\mathcal N$, an explicit positive remainder throughout the list and a general reduction on the polynomial coefficients. Section 6 gives a separate all-count corollary of classical BMV for a two-generator cone. No conclusion for all multiplicities and spectra is claimed.

## 2. Trace reduction

Mark one of the $m$ occurrences of $B$ and cycle it to the beginning. Each weak composition of $n$ into $m$ gaps then occurs $n+m$ times when marked linear words are counted, including periodic words. Since $m\binom{n+m}m=(n+m)\binom{n+m-1}{m-1}$, the mean is the uniform gap mean. This is the reduction in Hägele's paper.

For $m=4$ set $p=2$ for even $n$ and $p=4$ for odd $n$, $D=pn/2$, and $x_i=a_i^{1/p}$. Write
$$
 T(f)=\Re\sum_{i,j,k,l} B_{ij}B_{jk}B_{kl}B_{li}\,f(x_i,x_j,x_k,x_l).
$$
For real $f$ this functional is invariant under rotations and reversal of the four slots by cyclic substitution and Hermiticity. Let $\mathscr D f$ denote the **average** over the eight dihedral operations. Define
$$
 \Delta(x,y,z,w)=\sum_{i+j+k+l=n}x^{pi}y^{pj}z^{pk}w^{pl}
      -L(xyzw)^{pn/4}
$$
with nonnegative indices. Then $T(\Delta)$ is $L$ times the left side of (1). The balanced trace is real since one can cycle the factors to obtain the fourth power of $A^{n/8}BA^{n/8}$.

For real vector polynomials $F$ and $r=0,1$, the trace of the kernel
$$
 (xz)^r \langle F(x,y,z),F(x,w,z)\rangle \tag{2}
$$
equals
$$
 \sum_{i,k}(x_ix_k)^r
 \left\|\sum_j B_{ij}B_{jk}\, F(x_i,x_j,x_k)\right\|_2^2 . \tag{3}
$$
Indeed the sum over $l$ is the conjugate of the one over $j$. At $r=0$ the weight is one even at zero. This is Eriksson's opposite-vertex construction. The coefficients of a single cycle need not be positive.

## 3. Forced identifications beyond pruning zero diagonals

The following reduction explains why merely deleting unsupported monomials can leave a singular Gram problem. It is independent of the finite verification in §4.

Suppose $\Delta$ is the dihedral average of a sum of (2) with $F_r$ homogeneous of degree $D-r$ (collect terms with the same $r$ in a direct sum). Replace each $F_r$ by the direct sum of itself and its reflection in $x,z$, normalized by $\sqrt2$. This keeps the average and makes each kernel symmetric in the fixed slots as well as in $y,w$.

Let $v_{r,k,j}$ be the vector coefficient of $x^{D-r-k-j}y^jz^k$ in $F_r$, understood as zero if absent. For fixed $r,k$ and all $j\ge0$ with
$$
 2k+r+2j<D,
$$
the vectors are equal to $v_{r,k,0}$ if $p\mid j$ and zero otherwise. The reflected assertion also holds. Since the original components occur in the direct sum, the assertion applies before reflection as well.

**Proof.** Induct on $t=2k+r$. For $t+2j<D$ and $t+2l<D$, compare coefficients of $x^{2D-t-j-l}y^jz^tw^l$. The first exponent exceeds $D$, so $x$ cannot be a free slot in (2). Only the fixed-slot orientation contributes, with weight $1/2$. The central monomial is absent here. Hence
$$
 \sum_{\substack{r'=0,1\\u+v+r'=t}}
 \langle v_{r',u,j},v_{r',v,l}\rangle
 = 2\,{\bf1}_{p\mid t}\,{\bf1}_{p\mid j}\,{\bf1}_{p\mid l}.
$$
The only term with both layer numbers $2u+r',2v+r'$ at least $t$ is the desired $u=v=k,r'=r$. If $p\nmid j$, take $l=j$. Every other term vanishes by the earlier layer, leaving a squared norm equal to zero. If $p\mid j$, take the mixed difference at $(j,j),(0,j),(j,0),(0,0)$. Each other term has a constant earlier factor at these two indices. The right side cancels, giving $\|v_{r,k,j}-v_{r,k,0}\|^2=0$. This includes the base case without earlier terms. $\square$

Thus in the long-coordinate region the monomials that share a coefficient can be summed before the Gram search. This reduces the number of variables and removes forced null directions. The lemma alone does not guarantee feasibility.

## 4. Integer certificates and the remainder

The data [four-a.json](four-a.json) and [four-b.json](four-b.json) and the standalone [check.py](check.py) are part of the proof. The following specifies all identities checked, with no optimization or floating point required to validate them.

For each $n$ the positive integer $S$ is stored as `scale`. In a block with weight $r$, let $G$ be the list of groups of exponent triples and put
$$
 b_g(x,y,z)=\sum_{(i,j,k)\in g} x^i y^j z^k.
$$
All monomials have degree $D-r$. Read a symmetric integer matrix $M$ from its lower triangle in row order, diagonal included. The script verifies
$$
 S\Delta=\sum_{\rm blocks}\mathscr D\left[(xz)^r
 b(x,y,z)^\top M b(x,w,z)\right]. \tag{4}
$$
It retains all eight operations, including duplicates, and multiplies the left side by eight. Each pair of triples $(i,j,k),(i',l,k')$ contributes exponents $(r+i+i',j,r+k+k',l)$. It checks all resulting and all target coefficients, including cancellations off the target support.

Let $c_g=|g|$. The script checks $Mc=0$. In one weight-zero block, use the vector $u$ with entries $1,-2,1$ on the three singleton groups
$$
 ((D-jp)/2,jp,(D-jp)/2),\qquad j=0,1,2
$$
and zero elsewhere. Take $u=0$ in all other blocks. In each block the script checks
$$
 u^\top c=0,\qquad 65536M-Suu^\top\succeq0. \tag{5}
$$
Indeed the matrix kills $c$, whose last entry is positive. It suffices to check the leading principal submatrix deleting the last row and column, since one may subtract a multiple of $c$ from any test vector to zero its last coordinate.

**Integer positivity test.** Multiply this submatrix by $2^{32}$. At each step require the pivot $t$ to be positive. If $C$ is the remaining square of order $d$ and $v$ the vector next to the pivot, continue on
$$
 C-\lfloor vv^\top/t\rfloor-dI.
$$
Floor is entrywise, including for negative entries. The true Schur complement minus this integer matrix is $dI$ minus the entrywise fractional parts. The latter form a symmetric matrix with maximum absolute row sum less than $d$ for $d>0$. This is a rigorous lower bound in positive semidefinite order. All pivots pass in [checks.txt](checks.txt). Backward induction proves (5).

Apply (3) to (4) after retaining the rank-one term in (5). In that term keep only $i=k$. For the specified three monomials
$$
 u^\top b(x_i,x_j,x_i)=x_i^{D-2p}(x_j^p-x_i^p)^2.
$$
Squaring and summing gives (1) since $2D-4p=p(n-4)$. If $a_i\ne a_j$ and $B_{ij}\ne0$, one of $a_i,a_j$ is positive, so one of the two corresponding row terms is positive. This proves strictness including singular inputs. Commutation gives equality by inspection.

## 5. Return to the exponential comparison

For any $m\ge1$ put $A=e^H,B=e^K$. The product comparison implies the exponential comparison by [Hägele, Lemma 2](https://arxiv.org/abs/2611.00129). Specifically, the Araki–Lieb–Thirring inequality with power $s$ and trace exponent $m$ gives
$$
 \operatorname{Tr}((A^{n/(ms)}B^{1/s})^{ms})
 \le \operatorname{Tr}((A^{n/m}B)^m)
$$
for positive integers $s$. Taking the Lie product limit gives the desired exponential. At $m=4$ we keep the same remainder. Commuting positive definite matrices have commuting Hermitian logarithms.

## 6. A separate all-count corollary

Here $A,B\ge0$ and $m,n\ge1$ are arbitrary. Write $A=\sum_\alpha a_\alpha P_\alpha$ by distinct spectral values. Suppose all
$$
 X_\alpha=B^{1/2}P_\alpha B^{1/2}
$$
lie in a common cone generated by two positive semidefinite matrices $X,Y$, so $X_\alpha=c_\alpha X+d_\alpha Y$ with $c_\alpha,d_\alpha\ge0$. Then
$$
 \mathcal A_{n,m}(A,B)\ge\operatorname{Tr}((A^{n/m}B)^m). \tag{6}
$$
This includes arbitrary multiplicities if $A$ has at most two eigenvalues, regardless of their degeneracies or the dimension. For invertible $B$ the cone condition cannot cover three distinct spectral levels, by linear independence after congruence.

To see (6), use the marked-word identity and expand over spectral indices. Each ordered index list has traced weight $\operatorname{Tr}(X_{\alpha_1}\cdots X_{\alpha_m})$. Its scalar gap is the average over all weak compositions of $\prod_i a_{\alpha_i}^{k_i}$ minus $\prod_i a_{\alpha_i}^{n/m}$. The gap is permutation-invariant and nonnegative by AM–GM, including zeros by continuity. On grouping equal multisets the sum of the traced weights is a coefficient of
$$
 \operatorname{Tr}\left(\sum_\alpha t_\alpha X_\alpha\right)^m.
$$
By [Lieb–Seiringer](https://arxiv.org/abs/math-ph/0210027) and [Stahl](https://arxiv.org/abs/1107.4875), all coefficients of $\operatorname{Tr}(s X+tY)^m$ are nonnegative. Substitution of the two nonnegative linear forms preserves this property. This proves (6) without assuming positivity of individual cycle weights.

For two distinct eigenvalues and $m\ge2$, a noncommuting pair gives a strictly positive gap. In fact the coefficient with one occurrence of $X_1$ and $m-1$ of $X_2$ is $m\operatorname{Tr}(X_1 X_2^{m-1})$. It is positive since $\operatorname{Tr}(X_1 X_2)=\|P_1 B P_2\|_F^2>0$ and $X_2^{m-1}$ has the same support as $X_2$. The associated AM–GM gap is strict. The two-level argument is included as a consequence of the classical theorem. We make no separate priority claim for it.
