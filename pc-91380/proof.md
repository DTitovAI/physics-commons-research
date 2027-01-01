# No rank-two average mixing on 15 or 17 vertices

Denis Titov · [Physics Commons PC-91380](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91380) · partial result

## 1. Statement and inputs

**Theorem.** For every connected simple undirected graph on 15 or 17 vertices with unit edge weights and zero site energies, the ordinary real rank of the infinite-time average of $|\exp(-itA)_{uv}|^2$ differs from two. Here $A$ is the adjacency matrix. No spectral degree bound, simplicity hypothesis or regularity hypothesis is imposed.

Further consequences for putative rank-two graphs of odd order are as follows.

* There is no regular example for $7\le n\le27$.
* The Perron root cannot be integral for $7\le n\le21$, quadratic for $9\le n\le19$ or cubic for $9\le n\le21$.
* For $9\le n\le23$, an example with an odd vertex degree cannot have adjacency characteristic polynomial $X(X+1)^{n-1}$ modulo two.

The question asks about **all** odd orders from five onwards. [Kuprel's summary](https://github.com/Kuprel/oqm-a57/blob/5a651362b16982fcfa99a38a7aa306a22123187f/output/remaining.md) reports searches through 13 and gives 15 as the first order beyond those searches. Those earlier graph searches are not repeated here. The present work leaves larger odd orders, starting with 19, unresolved in general.

### Imported results and notation

Use the following two earlier results as lemmas. The precise versions matter.

1. [#14586, theorem part 1 and §1](https://github.com/gitchw/physics-commons-contributions/blob/7d73c069db612b6c742225f546a6104a41c3db54/pc91380/proof.md). For odd $n\ge11$ rank two forces at least five row classes. In an irregular graph this gives at least five different degrees.
2. [#15467, §§1–3](https://github.com/JRMark-Lab/openphysics/blob/3baf146a1b19be35a6930bc4c4c768fbf9bc942c/PC-91380/proof.md), building on [Kuprel's lift](https://github.com/Kuprel/oqm-a57/blob/5a651362b16982fcfa99a38a7aa306a22123187f/examples/jepa-Lift.tex). In the full large linkage class $I$ of §1 of that proof, every pair satisfies
$$
(\lambda_i-\lambda_j)/2\in\{0,1\}+\sqrt2 R. \tag{1}
$$
The proof there works on the entire class, including when it has size $n$. We also use the intermediate statement from its §§2–3 that each $b_i$ in (2) below is congruent to a bit modulo $2R$ (needed here only in the additional cubic argument).

The degree obstructions in #14586 and #15467 and the counts of high-degree roots in [#16235](https://github.com/fykuang02/open-problem/blob/5a336489cd2b3d657999ee42c335e33e7a398427/problems/PC-91380/README.md) leave the possibility of many high-degree roots. The argument here prices every pair of roots in the large class using an integer discriminant. It strengthens (1) in one branch, then uses a different real constraint to exhaust the remaining profiles.

## 2. Setup recalled for clarity

Assume rank two. The time integral kills distinct-frequency cross terms. Thus the average is the Gram matrix of
$$
 D_v=\bigoplus_\lambda (E_\lambda e_v)(E_\lambda e_v)^t
$$
in the trace inner product, with $E_\lambda$ the entire orthogonal projector. See [Coutinho, Godsil, Guo and Zhan](https://arxiv.org/abs/1709.03591) and the cited §1 of #14586. Each $D_v$ has trace one, so these points span an affine line. Their sum is the identity. In a multiple eigenspace the two extreme blocks must have independent ranges spanning that eigenspace, hence dimension two, and an interior block would have rank two. Thus only the two extremes would occur. The two endpoint blocks multiplied by their counts sum to the identity and so project onto perpendicular lines. Each line gives an eigenvector with constant nonzero absolute value on its class and zero elsewhere. The positive Perron vector is constant within each class. Orthogonality to it forces both sizes even. Thus at odd order the spectrum is simple.

Every squared real eigenvector profile is affine in a common coordinate $t_v$. One can take $t$ integral, of sum zero, with an odd entry. Indeed the diagonals of powers through $n-1$ span the squared profiles by Vandermonde inversion. Center a nonconstant such diagonal by multiplying by $n$ and subtracting its sum, then remove common powers of two. The degrees, given by the diagonal of $A^2$, are affine in $t$. Write $S$ for the odd positions of $t$, $E$ for the even positions, $s,e$ for their respective indicator vectors. The set $S$ has positive even size and $E$ has odd size.

Use a sufficiently large finite Galois extension of $\mathbb Q_2$, its valuation $v(2)=1$, valuation ring $R$ and residue field of characteristic two. A bar denotes passage to the residue field. Congruence modulo $2R$ is stronger than equality of residues. All dot products after extension are bilinear.

For clarity, the linkage argument of #15467 is as follows. Normalize columns to be integral with some unit entry. Link columns proportional by a unit modulo $2R$. On any unlinked pair, after a possible interchange, the profiles satisfy $x_u^2=g y_u^2+C$ with $g$ integral, by comparing the valuations of the two slopes (at most one slope vanishes by odd order and orthogonality). Put $r^2=g$ and take a coordinate $a_0$ of $x-ry$ of least valuation, necessarily below one. For $z=(x-ry)/a_0$ the equation $z_u^2+(2r/a_0)y_uz_u=C/a_0^2$ gives $\bar z=\mathbf1$ since some entry is one. Two disjoint unlinked pairs would yield perpendicular vectors both reducing to $\mathbf1$, impossible. Hence one class $I$ has at least $n-1$ members. All classes here refer to columns, distinct from the row classes in §1. Comparing the eigenvector equations gives common eigenvalue modulo $2R$ on $I$. Any omitted eigenvalue lies in $2R$ by trace zero and odd $n$, and is in $\mathbb Q_2$ by invariance of the unique omitted index.

For $i\in I$, the self-pairing is divisible by four by writing it as $(x_i-rx_j)^t(x_i-r'x_k)$ with linking units and three distinct indices. Thus the intercept of its squared profile is in $4R$ and the slope is a unit (compare one odd and one even position). Rescale to slope one. Then
$$
 x_i(u)^2=t_u+4b_i,\qquad b_i\in R,\qquad \bar x_i=s. \tag{2}
$$
The vectors $z=(x_i-x_j)/2$ are integral since squares agree modulo $4R$. In fact if a difference has valuation less than one, the sum has that same valuation. For $\delta=(\lambda_i-\lambda_j)/2$,
$$
 z_u^2+x_j(u)z_u=b_i-b_j,\qquad
 (A-\lambda_j)z=\delta x_i,\qquad x_j^t z=-2n b_j. \tag{3}
$$
Put $B=\bar A$. Then $Bs=a s$ with a bit $a=\bar\lambda_i$. Also $B\mathbf1=c s$ with a bit $c$ equal to one exactly when some degree is odd. This follows by comparing degrees at an odd and an even coordinate and using their even sum. In particular $Be=(a+c)s$.

## 3. The odd-degree cases

Assume $c=1$. We treat an omitted root reducing to $s$ by congruences on the degrees and the separate certificate in §5.

Suppose a root is omitted. Choose a corresponding primitive column $y$ over $\mathbb Z_2$. Its squares have the form $C+D t$ with $C,D\in\mathbb Z_2$ by comparing an odd and an even coordinate. Thus $\bar y$ is one of $s,e,\mathbf1$, and $B\bar y=0$. It cannot be $\mathbf1$. If $\bar y=s$, then $a=0$ and $D$ is odd. Here $nC=\sum_u y_u^2\equiv |S|\pmod 4$, so $C$ need not vanish modulo four. Instead, all odd squares in $\mathbb Z_2$ are $1\bmod 8$ and all even squares are $0\bmod 4$. Subtraction and division by $D$ give
$$
 t_u\equiv t_v\pmod 8\quad(u,v\in S),\qquad
 t_u\equiv t_v\pmod 4\quad(u,v\in E).
$$
Write $d_u=d_*+h t_u$ for the degrees. Both $h$ and $d_*$ lie in $\mathbb Z_2$ by taking differences across $S$ and $E$. Since $c=1$, the odd degrees occur exactly on $S$. Thus **all odd degrees agree modulo eight and all even degrees agree modulo four**. This is the mixed case in §5. There is no need to link $y$ to any other column.

The remaining possibility is $\bar y=e$, requiring $a=1$ since $Be=(a+1)s$. Conversely when $a=1$ trace zero rules out linkage of all $n$ roots, so this case covers every such graph. Now $C,D$ are both units. The even values of $y$ on $S$ show all $t_u$ there agree modulo four. The odd values on $E$ show all $t_u$ there agree modulo eight. If the latter were $2\bmod4$, then
$$
 x_i\equiv\kappa s+\sqrt2\,e\pmod{2R}.
$$
On $E$, both $As$ and $Ae$ vanish modulo two since $a=c=1$. The left side of $Ax_i=\lambda_i x_i$ would vanish modulo $2R$ on $E$ while the right side has valuation $1/2$. Therefore
$$
 x_i\equiv\kappa s\pmod{2R},\qquad \lambda_i\equiv1\pmod{2R}. \tag{4}
$$
The eigenvalue congruence follows at a position of $S$.

In (3), $y^tz=0$ implies $\sum_E z_u\equiv0\bmod 2R$. In fact **each** $z_u$ on $E$ lies in $2R$. Otherwise take a least valuation $\beta<1$ on $E$. Since $x_j(u)$ is in $2R$ there, (3) forces the same valuation $\beta$ everywhere on $E$ and equal nonzero leading residues after division by a common element of valuation $\beta$. Their sum cannot vanish in the residue field, since $|E|$ is odd. This proves the assertion and gives $b_i-b_j\in 2R$ by (3). On $S$, $w=z_u/x_j(u)$ satisfies $w(w+1)\in 2R$, so $w$ is zero or one modulo $2R$. Hence $z$ is $\kappa$ times a binary vector modulo $2R$. Applying (3) at an odd position proves the stronger lift
$$
 \delta\in\{0,1\}+2R. \tag{5}
$$


## 4. The discriminant comparisons

For $j$ distinct roots in $I$, (1) gives valuation at least
$$
 L(j)=j(j-1)+\left\lfloor (j-1)^2/4\right\rfloor
$$
for their squared Vandermonde. Indeed the half-differences from an anchor fall in two classes. Pairs within a class contribute at least one extra unit of valuation beyond the base two. The fewest such pairs occur for a balanced split. Under (5) replace $L(j)$ by
$$
 U(j)=j(j-1)+2\left\lfloor (j-1)^2/4\right\rfloor .
$$
A lower bound $b$ on valuation implies a lower bound $2^b$ on the real discriminant **when applied to the full root set of a monic integer polynomial** with distinct real roots. Only then do we use this implication.

For $k$ real points of centered sum of squares $V$, the squared Vandermonde is at most
$$
 H_k\left(\frac{V}{k(k-1)}\right)^{k(k-1)/2},
 \qquad H_k=\prod_{j=1}^k j^j. \tag{6}
$$
Here is a derivation. Translate and scale to zero mean and sum of squares $k(k-1)$. A maximum exists by compactness, and is positive, hence attained at distinct points. The Lagrange multiplier equations for the log give $2\sum_{j\ne i}(x_i-x_j)^{-1}=x_i$ by summing, then multiplying by $x_i$ and summing. Thus the monic root polynomial solves $f''-X f'+kf=0$ since the left side has degree below $k$ and vanishes at the roots. The unique monic solutions satisfy $f_k'=k f_{k-1}$ and $f_k=Xf_{k-1}-(k-1)f_{k-2}$ by differentiation and the equation. Therefore $\prod_{f_k(x)=0}|f'_k(x)|$ equals $k^k$ times the absolute resultant with $f_{k-1}$. Evaluating that resultant at the roots of $f_{k-1}$ and iterating gives $H_k$.

Put $m=n-1$, write $\rho$ for the Perron root and $T=\operatorname{tr} A^2=\sum d_v$. Then $0<\rho\le m$ and $T\le n\rho$ by the constant-vector Rayleigh quotient. For $n\ge11$ and an irregular graph, $\sum (d_v-T/n)^2\ge10$ by input 1. Five distinct integers alone have centered sum of squares at least that of five consecutive integers, by the pairwise-distance formula. Since $\rho^2\ge\|A\mathbf1\|^2/n$,
$$
 n\rho-T\ \ge\ \frac{10}{\rho+T/n}\ \ge\ 5/m .
$$
Write $\eta=5/m$ in this irregular case and zero otherwise. The $m$ non-Perron roots have centered sum of squares
$$
 V=T-\rho^2-\rho^2/m\le n\rho(1-\rho/m)-\eta.
$$
The sum of squares of their distances from $\rho$ is $T+n\rho^2$. Hence by (6) and arithmetic-geometric mean the full discriminant satisfies
$$
 D\le H_m\left(\frac{n\rho(1-\rho/m)-\eta}{m(m-1)}\right)^{m(m-1)/2}
 \left(\frac{n\rho(1+\rho)}m\right)^m. \tag{7}
$$

For $c=1$ the graph is irregular by parity. [check.py](check.py) partitions $[0,m]$ into 4096 equal intervals. It bounds the first numerator at the point closest to $m/2$ and the last at the right endpoint. Intervals with nonpositive first maximum are impossible. All powers and inequalities use integers after clearing denominators. The output gives **strict** upper bounds $D<2^b$.

| $n$ | $b$ | $L(n)$ | $U(n-1)$ |
|---:|---:|---:|---:|
|9|78|88|80|
|11|122|135|130|
|13|180|192|192|
|15|251|259|266|
|17|336|336|352|
|19|436|423|450|
|21|551|520|560|
|23|682|627|682|

Thus for $c=1$ the all-linked case is impossible at 15 and 17, including the strict comparison at 17. The omitted case with $\bar y=s$ still requires §5. For $c=1$ and $a=1$, equivalent here to the characteristic polynomial condition in §1, the exclusion extends through 23 within the table.

### Removing the Perron factor

Remove the entire irreducible rational factor of $\rho$, of degree $d$, giving a monic integer quotient of degree $k=n-d$. Its centered sum of squares is at most the centered sum for the non-Perron roots (center first at their mean, then minimize), hence at most $n(n-1)/4$. Thus its discriminant is at most
$$
 H_k\left(\frac{n(n-1)}{4k(k-1)}\right)^{k(k-1)/2}. \tag{8}
$$
At least $k-1$ remaining roots are linked. Comparing (8) with $2^{L(k-1)}$ gives the stated integral and quadratic exclusions. In a regular graph $\rho$ is integral and its column $\mathbf1$ is outside $I$, since its reduction differs from any unit multiple of $s$. In this case use $2^{L(k)}$, giving the regular exclusion through 27. The Python check performs each stated strict comparison.

For completeness, the following strengthening for cubic $\rho$ is independent of the finite profile test. If all remaining roots are linked use $2^{L(k)}$. Otherwise the three removed roots are all linked, and some removed root has odd local degree since the local degrees sum to three. Coordinate ratios of its eigenvector belong to this odd-degree extension of $\mathbb Q_2$ by simplicity. Its value group cannot contain $1/2$. By (2), comparing an even to an odd coordinate therefore forces $t_E\equiv0\bmod4$ entrywise. Comparing two odd coordinates forces all their $t$ values equal modulo four. Indeed otherwise the squared ratio differs from 1 by an element of valuation one, so its square root differs from 1 by valuation $1/2$, by factoring the difference of squares. We obtain $x_i\equiv\kappa s\bmod 2R$ throughout $I$, and $\lambda_i\equiv a\bmod 2R$.

If $a=0$, all remaining roots including the exception are in $2R$. Use $L(k-1)+2(k-1)$ in the exponent in (8), counting the gaps to the exception. If $a=1$, (5) still holds as follows. From (3), $s^t\bar z=0$, and $B$ is alternating, so $\bar z^t\bar z=0$ by the eigenvector equation for $z$. This says $\bar b_i+\bar b_j=0$ by orthogonality and (2). The bit congruence from input 2 now gives $b_i-b_j\in2R$. Hence $z_S$ is $\kappa$ times a binary mask modulo $2R$, of even weight since $s^t\bar z=0$. Apply $e^t$ to (3) modulo $2R$, using $Be=(1+c)s$, to obtain $\sum_E z_u\equiv0\bmod2R$. The same least-valuation argument as in §3 gives (5). Here we compare the **full** discriminant with $2^{U(n-1)}$ using the table, since regular graphs in this range are already excluded. This proves the additional cubic assertion.

## 5. Exhausting the remaining degree profiles

For $n=15,17$ two families remain. Either all degrees are even, or both parities occur with the restrictions derived in §3. The graph is irregular by §4. Input 1 gives at least five distinct degrees
$$
 1\le d_0<\cdots<d_{k-1}\le n-1.
$$
Write $m_0=d_0$, $M=d_{k-1}$. The positive Perron entries are constant within degree classes. Their squares are affine in the degree, with **positive** slope. Indeed for a unit Perron vector $p$ the Laplacian identity gives
$$
 \sum d_v p_v^2=\rho+\sum_{uv\in E(G)}(p_u-p_v)^2>T/n
$$
since the graph is connected and irregular. A constant or decreasing affine squared profile would give at most $T/n$.

Normalize the largest entry to one. With smallest entry $z\in(0,1)$ the entries are
$$
 x_i(z)=\sqrt{\frac{d_i-m_0+(M-d_i)z^2}{M-m_0}}.
$$
Select one vertex of each extreme degree. Write $a_i,b_i$ for the counts of their neighbors of degree $d_i$. Necessarily
$$
 \frac{a\cdot x(z)}{z}=b\cdot x(z)=\rho . \tag{9}
$$
The left side is strictly decreasing (some neighbor has degree above $m_0$ since $\rho>m_0$). The middle term is nondecreasing, and some neighbor has degree below $M$ since $\rho<M$. The end limits force a unique crossing. This avoids any assumption that the degree partition is equitable.

### Finite certificate

[profiles.cpp](profiles.cpp) exhausts the following necessary conditions. They allow extra possibilities, so exclusion is valid without constructing a graph.

1. Take every subset of at least five distinct integers in $[1,n-1]$ in each family. For the mixed family require both parities, one residue modulo eight among the odd degrees and one residue modulo four among the even degrees. There are at most eight entries in either family. Enumerate all weak compositions $a,b$ of $m_0,M$ into $k$ parts, excluding the impossible homogeneous extremes in (9). With $N_i$ the class sizes, simplicity implies
$$
 N_i\ge l_i=\max(1,a_i+[i=0],b_i+[i=k-1]).
$$
Drop pairs with $\sum l_i>n$.
2. Enclose the crossing of (9). With $Q=2^{44}$, at $z=t/Q$ compute $\lfloor Q x_i(z)\rfloor$ by integer division followed by an integer square root. The division may be rounded down before the square root. A floating estimate starts that root calculation, corrected in both directions by exact squaring. A floating bisection merely proposes an interval. For a nonzero left endpoint the code certifies $t(b\cdot X+M)<Q(a\cdot X)$ with $X_i=\lfloor Qx_i(t/Q)\rfloor$. At a right endpoint below one it certifies $t(b\cdot X)>Q(a\cdot X+m_0)$. Uncertified brackets are enlarged, up to the full interval. The endpoints zero and one are safe by the analytic limits. All subsequent bounds use monotonicity and the lower floors at the left and upper floors plus one at the right. The integers before products are below $2^{55}$ and all products and sums of products below $2^{105}$ in absolute value. Signed 128-bit arithmetic suffices.
3. The upper bound on $n\rho$ must reach $nm_0+\sum l_i(d_i-m_0)$. For each intermediate degree $d_j$, some weak composition $u$ of $d_j$ must give overlapping enclosures for $u\cdot x$ and $\rho x_j$ and satisfy $\sum_i\max(l_i,u_i+[i=j])\le n$.
4. Finally some positive integer sizes $N_i\ge l_i$ of sum $n$ must allow
$$
 \sum_i N_i(\rho-d_i)x_i=0. \tag{10}
$$
This follows by summing all adjacency equations. The test recursively tries every such choice, bounding both signs of each summand.

| family | $n$ | pairs entering step 2 | after step 3 | after step 4 |
|:---|---:|---:|---:|---:|
|even|15|954232|1|0|
|mixed, 25 degree sets|15|454505|15|0|
|even|17|11454180|91|1|
|mixed, 56 degree sets|17|4124434|43|0|

No mixed tuple survives. The only surviving even tuple has $d=(2,4,6,12,16)$, $a=(1,0,1,0,0)$, $b=(2,2,10,2,0)$. At $z=1/13$ the vector $13x=(1,5,7,11,13)$ has dot products 8 and 104 with $a,b$. Uniqueness of the crossing gives $\rho=8$ **exactly**. This contradicts the integral-root exclusion in §4. This completes both orders.

## 6. Reproduction and limitations

Run the commands in the [README](README.md) and compare [check.txt](check.txt). The code certifies the scalar inequalities and the finite exhaustion. The linkage lemmas, the lift and the reductions to those calculations require mathematical review. In particular the strict bound $D<2^{336}$ at 17 uses the degree spread, and the small graph searches cited in §1 are external context. The proof does not address all higher orders.

