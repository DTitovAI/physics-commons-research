# The one additional class on the paired AKLT tower

We can in fact count the full flat space. Keep the cell translation convention of [the AKLT calculation](aklt.md). Let $\mathcal F_r$ consist of Hermitian sums of cell range at most $r=j+1\ge2$ with a common eigenvalue across the entire tower on every sufficiently long ring. Then

$$
 \boxed{\dim_{\mathbb R}\mathcal F_r/\mathcal C_r=1,\qquad
 \dim_{\mathbb R}\mathcal F_r/\mathcal H_r=6j^2+4j+1.}
$$

In particular even allowing non-Hermitian local summands leaves one obstruction. The missing class already has a representative at paired range two. We give the proof, including why no other obstruction can occur. The Gram and row notation is that of [the boundary test](boundary.md). We do not impose invariance under a one-spin shift in these counts.

## 1. A polynomial primitive without the row condition

Center the density by its scalar per cell from [Section 2](proof.md) and put $Y=h_0 A^{[r]}$. Its cyclic insertion sum vanishes on every sufficiently long word as a polynomial. Use a row $a$ giving $I$ and write $Y_*$ for the evaluation on $a^r$. In a long identity run adjacent to a fixed physical word $w$, the slope in the run length is $\operatorname{tr}(Y_* A_w)$. It is zero. Constant matrices are spanned even at one cell, so $Y_*=0$.

For each nonempty word $w$ let $D(w)$ be the open matrix sum of all insertions touching the word inside $a^j w a^j$, leaving exterior indices free. For words separated by at least $j$ identities no insertion hits two of them. Taking a further long identity gap on the circle gives
$$
 \operatorname{tr}D(w)=0,\qquad
 \operatorname{tr}(D(w)A_v+A_wD(v))=0,
$$
and the three-word version with one insertion in each of the three possible positions summed. Work first over $\mathbb C(z)$. The second identity and nondegenerate trace pairing show that $D(w)$ depends linearly only on $A_w$, since the other matrices span the full algebra. Denote this map by $d$. Comparing the three-word identity with the two-word identity for the concatenation and a third test word gives the derivation rule
$d(PQ)=d(P)Q+P d(Q)$. Its values on matrix units are polynomials, since they are available via constant rows.

Put $C=\sum_i d(E_{i1}) E_{1i}$. The derivation rule applied to $E_{ab}E_{i1}$ gives $d(E_{ab})=[C,E_{ab}]$. Subtract from $Y$ the insertion $[C,A] A^{[j]}$. It has primitive $C A^{[j]}$ and exactly removes $D(w)$ by telescoping the commutators. Call the resulting insertion $Y'$.

For $|w|\ge j$ the open sum for $Y'$, now zero, consists of the internal insertions and two end contributions $L(w_{1:j}) A_{\rm rest}$ and $A_{\rm prefix} R(w_{\rm last\ j})$. These end arrays count precisely the insertions crossing the corresponding end. At length $j$ there is no internal insertion and no one insertion crosses both ends, so $L+R=0$. At length $j+1$ the unique internal insertion gives $Y'=(-L)A-A(-L)$. Restoring the removed commutator yields a polynomial primitive
$$
 Y=X A-A X. \tag{1}
$$

## 2. Degree and the only possible missing row

Write $U^s=[z]A^s$ for top letters and $U_w$ for their products. They span $Z,E_{21}$ at one cell. If $X$ has degree $m>j$, its highest array $W$ obeys $W U=U W$ since $Y$ has degree at most $j+1$. Slide past $j$ letters and use the invertible normalized top row $p=++/2$ with $U_p=Z$. Then $W_w=C' U_w$ where $C'=W_{p^j} Z^{-j}$. Substitution in the original one-step identity, with an invertible suffix, shows $C'$ commutes with both $Z$ and $E_{21}$, hence is scalar. Subtracting this scalar times $z^{m-j} A^{[j]}$ lowers the degree without changing (1). This proves existence with degree at most $j$. Any two such primitives differ only by a constant scalar times $A^{[j]}$.

Let $S_l=\operatorname{span}(Z^l,E_{21})$ for $l\ge1$. Put $W=[z^j]X$. The row condition on $Y$ means
$$
 W_v U_s-U_{v_1} W_{v_2\ldots v_j s}\in S_{j+1}. \tag{2}
$$
Apply it to all $p$ letters. The commutator with $Z$ has no upper-right entry, so $W_{p^j}$ is lower triangular. Modulo $S_j$ it is $c Z^{j+1}$ for one complex scalar.

Let $\phi_s$ be the coefficient of $Z$ in $U_s$. Only the cell $++$ has nonzero coefficient, equal to 2. Put $\phi_v=\prod_i\phi_{v_i}$. The array $\phi_v Z^{j+1}$ satisfies (2): the diagonal contributions cancel and the remaining products are multiples of $E_{21}$. Subtract $c$ times that array from $W$. The new value at $p^j$ is in $S_j$. Appending $p$ in (2) shows that whenever the shifted word has value in $S_j$, so did the original, since $U_{v_1} S_j\subset S_{j+1}$ and $S_{j+1} Z=S_j$. Shifting $j$ times proves the assertion for every word. Thus
$$
 X_v=X_v^{\rm row}+ c z^j \phi_v Z^{j+1},\qquad X_v^{\rm row}\in R_j.
$$

## 3. Hermiticity and the quotient

The defect of the extra summand is
$$
 4^j (yz)^j
 ( c Z^j\otimes Z^{j+1} -\bar c Z^{j+1}\otimes Z^j ),
$$
since $A_{++}=2z Z$ exactly. The total defect must commute with $T$, by Hermiticity of $h_0$. Its even block must have equal diagonal entries. At bidegree $(j,j)$ the ordinary row part already has equal even diagonal entries since its coefficient lies in $S_j\otimes S_j$. Hence $c$ is real. Conversely for real $c$ the extra defect vanishes on the even block and is diagonal on the odd block, so commutes with $T$ by its explicit form. The pure extra primitive therefore has an insertion satisfying both the row test by (2) and the Hermitian Gram test. It is realized by a Hermitian density. Its cyclic sum kills the whole tower, by (1).

Scalar gauge and changes of density by operator differences do not change $c$, since their primitives have allowed rows. A zero value is equivalent to admitting a bounded-range decomposition with possibly non-Hermitian summands by the no-increase result. This proves the first count. Combining with (D) proves the second. Right padding the extra primitive from width one keeps $c$ unchanged modulo allowed top rows, so the same class persists at all these ranges.
