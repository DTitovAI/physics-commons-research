# Two exact regions and a smaller error for the third negative eigenvalue sum

Denis Titov · [PC-90809](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90809) · partial result

## 1. Statement

Take a positive trace-preserving map from $M_m$ to $M_n$, $m\ge4$, $n\ge2$, and a pure input with Schmidt coefficients $s_1\ge\cdots\ge s_m\ge0$. Write $F_3=-(w_1+w_2+w_3)$ as in the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/6353). Normalize the ratios by
$$
 a=s_2/s_1,\qquad b=s_3/s_1,\qquad c=s_4/s_1,\qquad
 R_3=s_1^2(a+b+\max\{ab,c\}).
$$
Assume the map is **decomposable**. The same conclusions hold under the matrix hypotheses in §2.

**Theorem.** For all such $m,n$, put $d=\min(1,ab/c)$ when $c>0$, and $d=1$ at $c=0$. Then
$$
 F_3\le R_3+s_1^2 c(d+c-a-b)_+\le R_3+s_1^2 d^2/16. \tag{1}
$$
In particular, $s_1+s_4\le s_2+s_3$ gives the conjectured bound for every tail.

**For $m=4$** we have the stronger bound
$$
 F_3\le R_3+s_1^2\left(\min\{c,ab\}-\frac{c(a+b)}{1+c}\right)_+
 \le R_3+0.051\,s_1^2. \tag{2}
$$
Here $z_+=\max\{z,0\}$. This gives the conjectured bound also when $c(a+b-ab)\ge ab$, equivalently $1/s_1+1/s_4\le1/s_2+1/s_3$ for positive coefficients. Both exact regions include full-dimensional sets of strictly ordered positive coefficients. Transposition with $n=m$ attains the bound $R_3$ for every spectrum. No sharpness of the upper error in the intervening region is asserted.

**Comparison.** Y. Sultan Abylkairov's [#6426, Theorem G and Corollary H](https://github.com/sultan11th/physics-commons-research/blob/866c7b014bd0b919222010fd57482be4a1fe3eff/pc-90809/proof.md) give the error
$s_1^2 c(d-a)(d-b)/(d-c)$ for $d>c$, with zero at $d=c$, bounded by $(5\sqrt5-11)s_1^2 d^2/2$. We use his two-level comparison with diagonal compensation and star cut. We change the mixture of cuts, matching the second moments on the tail while varying which two coordinates are high. We also use complementation of the six edges in four dimensions. The [global spectral problem of Song and Chen](https://arxiv.org/abs/2508.11308) concerns witness spectra. Here the first marginal is specified. The later estimates in [#6854](https://github.com/OpenRSI-Foundation/physics-commons/issues/6854), [#9021](https://github.com/OpenRSI-Foundation/physics-commons/issues/9021) and [#12502](https://github.com/OpenRSI-Foundation/physics-commons/issues/12502) address other regimes, including the first target $m=3,k=2$. This note concerns the second target.

## 2. Reduction and a two-level estimate

Use the Schmidt basis. The Choi matrix $C=(\Phi(E_{ij}))_{ij}$ of a decomposable map has blocks $C_{ij}=Q_{ij}+\sum_l v_{lj}v_{li}^*$ with $Q\ge0$. This follows from Kraus representations of the completely positive map and the completely positive map after transposition. Set $H=Q-C$. We use just
$$
 -I\le H\le I,\qquad H_{ii}\le0,\qquad \|H_{ij}\|_1\le1\quad(i\ne j),\qquad C+H\ge0, \tag{3}
$$
where the norm is the trace norm. Indeed, trace preservation gives $\tau=(\sum_l v_{li}^*v_{lj})_{ij}\le I$ by taking the partial trace. For a block vector $(z_i)$ the quadratic form of $-H$ is the sum over $l$ of the swap forms on $\sum_i z_i\otimes v_{li}$. Its magnitude is bounded by the sum of their squared norms, at most $\sum_i\|z_i\|^2$. The off-diagonal bound follows by Cauchy–Schwarz and the diagonal signs are immediate.

For block weights $S=\mathrm{diag}(s_i)\otimes I_n$, the output is $SCS$. By the variational principle, it suffices to bound $\mathrm{Tr}(P SHS)$ for every rank-three orthogonal projection $P$. Use homogeneity to take $s_1=1$. For $i\ne j$ put
$$
 x_{ij}=2\operatorname{Re}\mathrm{Tr}(P_{ji}H_{ij}).
$$
Then $x_{ij}\le1$ by (3) and $\|P_{ji}\|\le1/2$, since $2P-I$ is unitary. Also $\sum_{j>1}x_{1j}\le3$ by pairing $P$ against the off-diagonal cut of $H$ between index 1 and all others. This cut is half the difference of $H$ and its conjugate by the diagonal sign flip at 1, hence is contractive.

**Pair estimate.** For a chosen pair $A$ and $0\le t\le1$, take weights $p_i=1$ on $A$ and $p_i=t$ elsewhere. Use coefficients $p_i p_j$ on off-diagonal blocks of $H$ but $t p_i$ on the diagonal. Denote the resulting Hermitian operator by $Z_A(t)$. Then
$$
 \mathrm{Tr}(P Z_A(t))\le 1+2t. \tag{4}
$$
The cost $1+2t$ equals the sum on any triangle containing $A$ and on any three-edge star centered at an endpoint of $A$.

Here is a direct compression proof of this instance of the comparison in §7 of #6426. Let $N$ on $A$ be the negative of the block diagonal of $H_A$, the compression of $H$ to $A$. Then $K=H_A+N$ has zero diagonal and $\mathrm{Tr}(K_+)=\|H_{ij}\|_1\le1$ for $A=\{i,j\}$. The cases $t=0,1$ follow at once. Take $0<t<1$, $\mu\ge0$ and $\lambda=t+(1-t)\mu$. Restrict the high component to the spectral subspace $K\le\mu$. On a high unit vector from this subspace and an arbitrary low unit vector let the compression of $H$ be
$$
 \begin{pmatrix} h & j\\ \bar j & g \end{pmatrix}.
$$
Then $h\le\mu$ and the high entry for $Z_A(t)$ is at most $h+(1-t)(\mu-h)$. The low entry is $t^2g$ and the off-diagonal entry is $tj$. Since $|j|^2\le\min\{(1-h)(1-g),(1+h)(1+g)\}$, the Schur complement uses the estimate
$$
 h+\frac{t^2|j|^2}{\lambda-t^2g}
 \le\frac{\lambda h+t^2}{\lambda+t^2h}
 \le t+(1-t)h .
$$
For the first inequality the maximum over $g$ occurs at $-h$, by monotonicity of the two fractions on either side. For the second the middle expression decreases weakly in $\lambda$. If $h\le0$, put $\lambda=t$ and use $h(1-h)\le0$. If $h\ge0$, put $\lambda=t+(1-t)h$. The cleared difference is $t(1-t)^2h(1-h)\ge0$.

Thus $Z_A(t)$ has quadratic form at most $\lambda$ on a subspace of codimension $\#\{\lambda_i(K)>\mu\}$. Integrating the resulting eigenvalue count yields $\mathrm{Tr}((Z_A(t)-tI)_+)\le(1-t)\mathrm{Tr}(K_+)$, giving (4).

We combine these estimates with nonnegative weights. Exact matching of off-diagonal coefficients and a combined diagonal coefficient **at most** $s_i^2$ suffice for an upper bound, by the negative sign of $H_{ii}$.
## 3. Exact triangle region in every input dimension

We may raise every tail entry after the fourth to $c$. Indeed the original weighted matrix is $D S'HS'D$ for a diagonal contraction $D$ and raised weights $S'$. The test matrix $DPD$ is a positive contraction of trace at most three. The same proof of (4) gives cost at most $1+2t$ for it. The pair and cut bounds also hold for it. In what follows $P$ can therefore be any positive contraction of trace at most three.

Write the first three weights as $p_1,p_2,p_3$ in descending order, without requiring $p_1=1$. Suppose
$$
 p_1+c\le p_2+p_3 .
$$
This implies $p_1 c\le p_2p_3$ since $(p_2-c)(p_3-c)\ge0$. It suffices by continuity to take $p_3>c$. Put
$$
 x_i'=p_i-c,\quad h=(p_1+p_2+p_3-c)/2,\quad r_i=h-p_i\ge0.
$$
For $\{i,j,k\}=\{1,2,3\}$ we have $x_i'=r_j+r_k$. For the pair $\{j,k\}$ seek a nonnegative measure on $[0,1]$ of total mass $u_i$, first moment $v_i$, and second moment $w_i'$ (primes distinguish these numbers from output eigenvalues). Choose
$$
 w_i'\ge\frac{c^2 r_i^2}{x_j'x_k'},\qquad
 \sum_i w_i'=c^2,\qquad v_i=w_i'+cr_i,\qquad u_i=w_i'+p_jp_k-cp_i. \tag{5}
$$
There is room to distribute the surplus freely since
$$
 x_1'x_2'x_3'-\sum_i x_i'r_i^2=2r_1r_2r_3\ge0.
$$
Indeed $u_i-2v_i+w_i'=x_j'x_k'$, so $u_i\ge v_i\ge w_i'\ge0$ and $u_i w_i'-v_i^2=w_i'x_j'x_k'-c^2r_i^2\ge0$. Realize the moments with mass $v_i^2/w_i'$ at $w_i'/v_i$ and the rest at zero. If $w_i'=0$, then $v_i=0$ and only the point zero is needed.

Integrate (4) for $\{j,k\}$ against these measures and sum over $i$. The coefficient at the edge $jk$ is $u_i+v_j+v_k=p_jp_k$. From $i$ to any tail index it is $w_i'+v_j+v_k=cp_i$. Two tail entries give $\sum_i w_i'=c^2$. Diagonals on the first three get $cp_i\le p_i^2$, and the other diagonals get $c^2$. The combined cost is $\sum_i(u_i+2v_i)=\sum_{j<k\le3}p_jp_k$, the exact triangle bound.

## 4. The all-dimension error

Return to the ratios $1,a,b,c$. At $c=0$ the pair caps suffice. Otherwise start at the exact upper weight $p_1=a+b-c$ with $p_2=a,p_3=b$. If $1$ is smaller, §3 already applies. Increasing the first weight by $\Delta\ge0$ from $p_1$ costs at most
$$
 \Delta\left((a-c)x_{12}+(b-c)x_{13}+c\sum_{j>1}x_{1j}\right)\le\Delta(a+b+c)
$$
by the cut and pair bounds, after dropping the nonpositive diagonal change. The target grows at rate $a+b$ up to the tie $ab/c$ and $a+b+c$ from that point onwards. This gives (1), since $ab/c\ge a+b-c$.

For $d>c$ the old error divided by $s_1^2$ is
$$
 c(d+c-a-b)+\frac{c(a-c)(b-c)}{d-c},
$$
so the new one never exceeds it. At $d=c$ both vanish. Since $a+b\ge2\sqrt{dc}$, the error in (1) is at most $c(\sqrt d-\sqrt c)^2\le d^2/16$.

## 5. Four inputs

**Exact star region.** Suppose $c(a+b-ab)\ge ab$ with $c>0$. This implies $c\ge ab$. Scale the coefficients $(1/c,1/b,1/a,1)$ by $\sqrt{abc}$, giving the reciprocal data in reverse order. They satisfy the triangle condition in §3. Use (5) for these data, return to the original indexing and replace each high pair by its complementary pair, preserving its measure.

In four dimensions the new coefficient at any off-diagonal edge is the previous coefficient at the complementary edge. The reciprocal scaling therefore gives exactly the required products. The combined cost is $a+b+c$. To check the diagonals, index the flipped pairs by their leaf weight $q\in\{a,b,c\}$, treating repeated entries by index. Write $u_q,v_q,w_q'$ for their moments and $r,s$ for the other two leaf weights. We have
$$
 W_0=\sum_q w_q'=abc,\qquad
 V_0=\sum_q v_q=(ab+ac+bc-abc)/2,
$$
the second identity by summing the three leaf-to-leaf coefficients. The first diagonal is $V_0\le1$ by monotonicity on the unit cube. A leaf has diagonal $v_q+W_0-w_q'=V_0+W_0-rs$ because $rs=V_0-v_q+w_q'$. Twice its slack is
$$
 2q^2-q(r+s)+rs-abc=(q-r)(q-s)+q(q-rs).
$$
This is nonnegative for $q=a,c$, since $c\ge ab$. For $q=b$ the expression is affine in $c$ on $[ab/(a+b-ab),b]$. Its endpoint values are $2b^3(1-a)/(a+b-ab)$ and $b^2(1-a)$. This validates the diagonal comparison. Degenerate cases follow by continuity or the pair caps.

**Remaining region.** Now $a+b<1+c$ and $c(a+b-ab)<ab$. Set
$$
 x=\frac{a-bc}{1-c^2},\qquad y=\frac{b-ac}{1-c^2},\qquad z=c(x+y)=\frac{c(a+b)}{1+c}.
$$
These numbers are nonnegative, $x+y<1$ and $z<\min(c,ab)$. Apply (4) to pairs $12,13$ with low value $c$ and weights $x,y$. Add the two pairs $14,23$ with low value zero and weights $c-z,ab-z$ respectively. The products on $12,13$ are $x+cy=a$ and $y+cx=b$. Those on $24,34$ are $ca,cb$ and the remaining products are exactly $c,ab$. Diagonals are $z,ca,cb,c^2(x+y)$, within budget. The cost is
$$
 (1+2c)(x+y)+c-z+ab-z=a+b+c+ab-z .
$$
Subtracting $a+b+\max(c,ab)$ gives (2). In the two exact regions the positive part in (2) vanishes. For $c\le ab$ the saving over (1) follows by division of the positive error by $1+c$. For $c\ge ab$ it follows from $ab-c(a+b)/(1+c)\le ab+c^2-c(a+b)$ whenever $a+b\le1+c$. Otherwise the error is zero.

For fixed $a,b$ this positive part is largest at $c=ab$. Below the tie $c(1-(a+b)/(1+c))$ increases wherever positive, and above the tie the expression decreases. With $p=\sqrt{ab}$ the value at the tie is at most $p^2(1-p)^2/(1+p^2)$. Its interior maximum occurs at $p^3+2p=1$. The root lies between $0.45339$ and $0.45340$, giving a bound below $0.051$.

## 6. A limit of this proof strategy

Take $m=4$, $0<b\le a<1$, $c=ab$. No nonnegative mixture solely of (4) matching the six off-diagonal entries can have cost exactly $R_3$ in the normalized units. Indeed the triangle $123$ and the star centered at $1$ both attain the target. Each must therefore attain the cost in every constituent of positive weight. For $t<1$ this allows only pairs $12,13$. At $t=1$ assign the constituent to either pair. Write $U,V,W$ for the aggregate zeroth, first and second moments. Edges $12+13$, $14$ and $24+34$ force respectively
$$
 U+V=a+b,\quad V=c,\quad V+W=c(a+b).
$$
But $UW-V^2=c(a+b)(a+b-1-c)<0$, contradicting Cauchy–Schwarz. This obstruction concerns only the indicated method. Neither it nor the positive error gives a counterexample to PC-90809.

[Exact rational diagnostics](check.py) · [output](check.txt). They test the identities, budgets, and scalar comparison. The proof above is analytic. The middle region of the second target, the first target for general positive maps and the full question remain unresolved here.
