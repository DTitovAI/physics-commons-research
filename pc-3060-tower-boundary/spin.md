# Exact obstruction counts with one-spin translation symmetry

We now return to **microscopic** range $r$ and one-spin translation invariance for the full even periodic AKLT tower. Consider Hermitian sums acting by one scalar on the whole tower on each sufficiently long ring. Quotient by sums admitting Hermitian individual eigenoperators at **any** uniformly bounded range. In this quotient the real dimension is

$$
\begin{array}{c|c}
r& \text{dimension}\\ \hline
1&0\\
2&1\\
2k+1,\ k\ge1 & 3k^2+k\\
2k,\ k\ge2 & 3k^2-2k+{\bf 1}_{k\ {\rm odd}} .
\end{array} \tag{S}
$$

The same answer holds with the individual terms restricted to the input range. In particular the beginning is $0,1,4,8,14,22,30,40$. In contrast with unrestricted cell densities, every such flat sum admits individual **complex** eigenoperators at some bounded range. At $r\ge3$ one can already use range $r$ for these too. The earlier [PC-3074 computation](https://github.com/OpenRSI-Foundation/physics-commons/issues/481) gave the first three matched-range numbers. We use the [paired calculations](flat.md) and prove the formulas here.

## 1. Splitting a paired primitive

Write $P=P(z)$ for the one-spin array of [the AKLT conventions](aklt.md) on the first sublattice, $P^-=P(-z)$ on the second. Thus $A=P P^-$. A superscript minus on a polynomial array means evaluation at $-z$. Write $P_{[n]}$ for the alternating product starting with $P$. Subtract the flat scalar per spin from the density, as obtained from the paired test divided by two.

First take $r=2k+1$, also allowing a shorter density padded on the right. Put $Y=h_0 P_{[2k+1]}$. The paired insertion is $Y P^-+P Y^-$. By the polynomial primitive proof it equals $X P P^- -P P^- X$ for a width-$2k$ array of degree at most $k$. Therefore
$$
 (X P-Y)P^-=P(Y^-+P^- X).
$$
The physical zero letter of each one-spin array is an invertible constant. Contract first on that letter at one end, then at the other. This gives a polynomial array $W$ satisfying
$$
 Y=XP-PW,\qquad Y^-=W P^- - P^- X.
$$
In particular $W$ solves the paired problem starting at the second sublattice. It differs from $X^-$ by a polynomial scalar times $P_{[2k]}^-$, by the sliding and identity-row argument. That scalar must be constant: $P W$ has degree at most $k+1$ and $P P_{[2k]}^-$ has a nonzero coefficient at degree $k+1$ on the all-plus word. Averaging the solution pair $(X,W)$ with $(W^-,X^-)$ now gives $W=X^-$ without exceeding the degree bound.

The following odd-word spaces will also be used in stripping. In the symmetric virtual gauge and for $l\ge2$ the space of rows of $P_{[2l-1]}$ is
$$
 U_l=\operatorname{Mat}_2(\mathbb C[z]_{\le l-2})
 +z^{l-1}\operatorname{span}\{E_{11},E_{22},E_{21},
 E_{12}+(-1)^l z E_{21}\}. \tag{2}
$$
This follows by multiplying (A) at $l-1$ by the three one-spin letters. In detail, the invertible zero gives all lower degrees and the top diagonal $Z^l$ and $E_{21}$ at degree $l-1$. The top $E_{21}$ of the even word times the plus gives $E_{22}$. Multiplying the top $Z^{l-1}$ by the plus gives the linked off-diagonal pair. Lower-degree terms times a plus add at most a first-column term at degree $l-1$. At $l=1$ the same formula with no lower degrees gives the enlarged space $U_1$. Actual physical rows lack the scalar diagonal direction.

In the notation of the [exceptional class](flat.md), the part of $X$ outside allowed even rows is $c z^k \phi_v Z^{k+1}$. The ordinary row part gives allowed rows for $XP-PX^-$. On the all-plus word the extra contribution is proportional to
$$
 c z^k (Z^{k+1} P^+ -(-1)^k P^+ Z^{k+1})
 =2\sqrt2 c z^k (E_{12}+(-1)^k z E_{21}).
$$
Here $P^+$ denotes the physical plus letter. This violates (2) at $l=k+1$ unless $c=0$. So the even-width primitive has physical rows.

For range $r=2k$ remove the final identity padding from the preceding result. If $Y_0=h_0 P_{[2k]}$ then $P X^-=(X-Y_0)P$. Contract the first zero letter to write $X^-=B^- P$, hence $X=B P^-$. Cancel the final letter using the zero. We have obtained in both parities, with $j=r-1$,
$$
 h_0 P_{[r]}=B P((-1)^j z)-P B^- . \tag{3}
$$
For odd range use $B=X$. For even range the rows of $B$ are in $U_k$: a row $F$ satisfies $F P^-_s\in R_k$ for all letters. The zero letter gives $\deg F\le k$ with leading coefficient in $\operatorname{span}\{Z^{k+1},E_{21}\}$. The plus letter eliminates the diagonal there by the coefficient of $z^{k+1}$. At degree $k$ the diagonal of $F P^-_+$ has to be proportional to $Z^k$, which gives $[z^k]F_{21}=(-1)^k[z^{k-1}]F_{12}$. This is precisely (2) with the enlargement for $k=1$. Conversely both $U_k P^-$ and $P U_k^-$ have allowed even rows, directly by multiplication (also for the extra constant identity when $k=1$).

## 2. The Hermitian test at arbitrary range

For an array $B$ of width $j$ form its mixed defect $\Delta$ as before with reference $P_{[j]}$. Denote the one-spin transfer by $T_+$ and its simultaneous sign flip in $y,z$ by $T_-$. The output of (3) has allowed rows, and is realizable by a Hermitian density precisely if
$$
 \Delta T_{(-1)^j}=T_+\Delta^- . \tag{4}
$$
This follows by expanding its Gram defect. Primitive ambiguity is only a constant scalar times the reference. For even width combine two consecutive differences and use paired uniqueness. For odd width right-pad once to even width and use the same argument, cancelling the padding by a zero letter. This changes the defect by one real scalar multiple of $i$ times the reference transfer.

A bounded Hermitian decomposition implies precisely that the defect can be made zero by that gauge. Indeed right-pad the primitive once if needed to even width and pair the two insertion positions. Its defect is either unchanged or multiplied by the final one-spin transfer. The paired test forces this defect to vanish up to scalar gauge, by uniqueness and the absence of a range increase there. The padding transfer is invertible over the rational function field. Conversely zero defect gives a Hermitian physical primitive at width $j$ by the row test. For $j=1$ the extra scalar diagonal row drops out in the zero-defect case: the three physical letters are linearly independent, so the components with exactly one extra index in the defect force all those scalar coefficients to vanish. Inserting the resulting physical boundary difference gives the desired Hermitian terms directly on $r$ spins.

As in (D), changing a density by a Hermitian difference does not affect the class. The real dimension sought is the complex dimension of the solutions of (4) in the tensor square of the allowed row space (conjugated first leg), less one scalar. For $j=1$ exclude the component with **both** legs in the extra scalar direction. Indeed the first part of a Gram defect has the first leg physical and the second arbitrary in $U_1$. Antisymmetrization realizes every anti-fixed element with at least one physical leg. For all other widths both legs are physical. Equation (4) respects this exchange. The preceding arguments give necessity, sufficiency and the kernel of this dimension calculation.

## 3. Counting the polynomials

Applying the sign flip to (4) and composing shows that $\Delta$ commutes with the paired transfer (the two products in opposite orders agree). Thus its even virtual block is
$$
 \begin{pmatrix}a&b'\\(1+yz)b'&a\end{pmatrix}.
$$
It commutes with the one-spin even transfer, whose diagonal is $1,1$ and off-diagonal entries are $2,2(1+yz)$. Hence $a,b'$ are even in total degree by (4). On the odd virtual block $T_+=-I-2M$ with $M=\left(\begin{smallmatrix}0&z\\ y&0\end{smallmatrix}\right)$. Write the even-in-total-degree part of the odd block of $\Delta$ as
$$
 E=\begin{pmatrix}t+w&d\\ f&t-w\end{pmatrix}.
$$
Its odd-in-degree part is $ME-EM$ for even $j$ and $ME+EM$ for odd $j$, by (4). The remaining equation follows from $M^2=yz I$. Count even polynomials on an $m$ by $n$ coefficient rectangle starting at zero by $C(m,n)=\lceil mn/2\rceil$.

**Even $j=2k$.** In the notation above the odd block is
$$
 \begin{pmatrix}t+w+zf-yd&d-2zw\\f+2yw&t-w-zf+yd\end{pmatrix}.
$$
The two separate top tests in (A) give $a$ a $(k+1)\times(k+1)$ rectangle, and $b',t-(-1)^k a,w$ a $k\times k$ rectangle each. The rectangles for $d,f$ are respectively $k\times(k+1)$ and $(k+1)\times k$ (first index is $y$). Require $zf-yd$ to have no terms at either top degree $k$ or higher. Its possible forbidden positions are $(k,l),(l,k)$ with $0\le l<k$ and $k+l$ odd. These $2\lceil k/2\rceil$ conditions are independent by the coefficients of $y^{k-1}z^l$ in $d$ and $y^l z^{k-1}$ in $f$ respectively. This gives
$$
 C(k+1,k+1)+3C(k,k)+2C(k,k+1)-2\lceil k/2\rceil-1=3k^2+k .
$$

**Odd $j=2k-1$.** Now the odd block is
$$
 \begin{pmatrix}t+w+yd+zf&d+2zt\\f+2yt&t-w+yd+zf\end{pmatrix}.
$$
For each factor the term of degree $k$ is only in the lower-left position and equals $(-1)^k$ times the upper-right coefficient one degree earlier. For example the coefficient of $y^k$ in the lower-left two-by-two block is $(-1)^k$ times the $y^{k-1}$ coefficient of the upper-right block. This gives
$$
 [y^k] (f+2yt)=(-1)^k[y^{k-1}]b',\qquad
 z[y^{k-1}]b'=(-1)^k[y^{k-1}] (d+2zt).
$$
The other leg interchanges $y,z$ and $d,f$. Splitting by total parity, the free $a,b',w$ have $k\times k$ rectangles. The top row and column of $t$ are fixed by $2t=(-1)^k b'$ there. The remaining rectangle of $t$ is $(k-1)\times(k-1)$. The $d,f$ rectangles have sizes $(k-1)\times k$ and $k\times(k-1)$, so the diagonal corrections automatically fit. This gives
$$
 3C(k,k)+C(k-1,k-1)+2C(k-1,k)-1=3k^2-2k+{\bf1}_{k\ {\rm odd}}.
$$
At $k=1$ one must further discard the double-scalar component. It is the nontrivial equation $a+t=0$ by tracing both virtual legs, giving dimension one. At range one the paired scalar action on the two-spin row columns already forces a scalar one-spin density: the pair $++$ is isolated by the top diagonal row, and the two orderings of plus and zero can be separated by the constant and linear off-diagonal coefficients. Thus plus and zero have the same eigenvalue. The two-spin column with nonzero minus-plus coefficient forces the remaining diagonal entry to agree, by Hermiticity. This completes (S).
