# A 22-visit obstruction for the fifth-order Kepler test

Denis Titov · PC-91063 · Partial result

**Theorem.** In the equal-precision model of [PC-91063](https://openrsi.foundation/openrsi-physics/commons/p/PC-091063/), no 22 real visits spanning at most $8/5$ turns attain the required fifth-order coefficient. Repetitions are allowed and no symmetry or rank assumption is imposed.

The [original note by Xinglang Zhang and Zhiqing Cui](https://github.com/DelicateNorman/kepler-velocity-visits/blob/842ae375042f2d05c29ebd028b8b7d71036b3d19/proof.pdf) gives $22\le N_*\le28$. Combining that result with this exclusion gives $23\le N_*\le28$. The proof below addresses the lower endpoint. It does not verify the construction of size 28 or settle the minimum.

## 1. Necessary tests

We recall the necessity argument of §§3–4 of the original note, since a rank restriction here would affect the conclusion. Use radians for $t$, put $z_j=\exp(i t_j)$ and omit the visit index inside sums. A successful schedule must satisfy

$$
 \sum z^k=0\quad(k=2,3,\ldots,10,12),\qquad
 \sum t z^k=0\quad(k=4,5,7,8).                                      \tag{1}
$$

Indeed, write $A=e^{i\phi}$, $b=e\exp(iM)$ with $e$ the small eccentricity, and $\psi=\phi+M$. In the convention $H=\Re\sum_{j\ge1} C_j\exp(ijnt)$ the coefficients have the form

$$
 C_j(A,b)=A b^{j-1}p_j(|b|^2)+\overline A b^{j+1}q_j(|b|^2),
 \qquad p_j(0)=\frac{j^j}{2^{j-1} j!},\quad C_1=A .
$$

For clarity, changing variables to the eccentric anomaly in the Fourier integral cancels the denominator. The cosine and sine factors give amplitudes $X_j=2(1-r^2)J_j(jr)/r$ and $Y_j=2\sqrt{1-r^2}J'_j(jr)$ at $r=|b|$, by expanding $\exp(ijr\sin E)$. The half-sum and half-difference of $X_j/X_1,Y_j/Y_1$ give the displayed form since both ratios start with the same multiple of $r^{j-1}$ and advance by even powers. The tail after harmonic $L$ is $O(|A|r^L)$ in uniform norm. One way to see the uniform bound is to expand the implicit equation $E=u+r\sin E$ around $r=0$ on the compact anomaly circle. At order $m$ the correction to $E$ has trigonometric degree at most $m$ by induction, so the velocity at order $m$ has degree at most $m+1$. Taylor's uniform remainder and bounded finite Fourier projection give the claim.

At nominal frequencies 1 and 2 choose outer fit $(U,v)=(A,-b)$, inner amplitude $B_0=2 C_2(A,b)$ and $C_2(B_0,c_0)=2C_4(A,b)$. The map $c\mapsto C_2(B,c)/B=c+O(|c|^3)$ has derivative $I+O(|c|^2)$ uniformly in the phase of $B$. This gives $B_0=2Ab+O(e^3)$ and $c_0=4b^2/3+O(e^4)$. Odd outer harmonics cancel. The residual sixth coefficient is

$$
 2\big(81/40-(9/8)(4/3)^2\big)Ab^5+O(e^7)=Ab^5/20+O(e^7).
$$

One can prescribe the four complex residuals at frequencies 1 through 4 to leading order $e^5$. Take $U=A-e^5 a_1$ and $v=-b+e^4 w$. The third residual divided by $e^5$ tends to $(9/4)A\exp(iM)w$, so $w$ is free to match $a_3$. Set $B=C_2(A,b)-C_2(U,v)-e^5a_2$ and solve $C_2(B,c)=C_4(A,b)-C_4(U,v)-e^5a_4$. These adjustments to $B,c$ are $O(e^4)$ and preserve the displayed leading sixth term. The fifth residual is $o(e^5)$ by the expansion, and higher terms beyond six are $o(e^5)$ by the tail bound. Frequency changes $e^5 h$ and $e^4 l$ add $h t\sin(t+\phi)$ and $2l t\sin(2t+\psi)$ after division by $e^5$, up to $o(1)$, by smoothness on the fixed time window. The offset supplies the constant. All choices with fixed coefficients are admissible for sufficiently small $e$.

Thus $20\limsup e^{-5}D_e$ is at most the RMS distance from $g=\cos(6t+5\psi-4\phi)$ to the span of the constant, sines and cosines of orders 1 through 4 and the two time-weighted sines, for every phase pair. If the target is attained then $\|g\|^2\ge1/2$ for every pair. Its phase average is $1/2$, so equality holds everywhere and $g$ is orthogonal to each column. The squared norm supplies order 12. The unweighted columns supply orders 2 through 10. The two products with weighted sines have distinct phase characters $(5,-3),(5,-5),(6,-4),(4,-4)$ in $(\psi,\phi)$ up to sign. Their coefficients give the four weighted sums. No inversion of a design matrix is involved.

## 2. Reduction to one parameter

Translate all times so $p=\sum z\ge0$ is real. This preserves (1) and the span. Let $a_j$ be the elementary symmetric functions of the 22 roots, with $a_0=1$ and $a_{22}=\lambda$. Since $|z|=1$,

$$
 |\lambda|=1,\qquad a_{22-j}=\lambda\overline{a_j}.
$$

The Gram matrix of the powers 0 through 10 is tridiagonal with diagonal 22 and neighbors $p$. Testing the sine eigenvector of frequency $11\pi/12$ gives $p\le11/\cos(\pi/12)<57/5$. Newton's identities using (1) give $a_j=p^j/j!$ up to $j=10$ and

$$
 11a_{11}=p a_{10}+\sum z^{11},\qquad
 12a_{12}=p a_{11}+p\sum z^{11},\qquad
 a_{12}=p a_{11}-p^{12}/(12\cdot10!).                            \tag{2}
$$

**Zero branch.** If $p=0$ the monic polynomial is $z^{22}-a_{11}z^{11}+\lambda$. The multiset consists of two regular 11-gons, possibly identical. Write their times in turns as $\alpha+j/11+h_j$ and $\beta+j/11+l_j$ with arbitrary integer lifts, $0\le j<11$. Write $\zeta=\exp(2\pi i/11)$. For $k=4,5$ the scaled weighted sum for the first polygon, after removing its phase, is

$$
 C_{k,h}=(1-\zeta)\left(-\frac1{1-\zeta^k}+\sum h_j\zeta^{kj}\right).
$$

This follows by differentiating the finite geometric sum. In $\mathbb Z[\zeta]$ localized at $(1-\zeta)$ its residue is $-1/k$ in $\mathbb F_{11}$, since the eleventh cyclotomic polynomial at 1 is 11 and $(1-\zeta^k)/(1-\zeta)$ has residue $k$. This holds for both polygons. For $w=\exp(2\pi i(\beta-\alpha))$, (1) gives $w^k=-C_{k,h}/C_{k,l}$. The right sides are units of residue $-1$. Their fifth and fourth powers respectively would agree as complex numbers but have opposite residues. This is impossible.

**Positive branch.** Equations (2) and reciprocity imply

$$
 a_{11}=\frac{p^9}{10!}(\lambda+p^2/12),\qquad
 (1-\lambda)(1-p^2/12)=0.
$$

For $\lambda=1$ multiply the monic polynomial on $z=\exp(i\theta)$ by $12\cdot10!\, z^{-11}$. Its zero equation in $x=\cos\theta$ becomes

$$
 P_p(x)=24\cdot10!\sum_{j=0}^{10}\frac{(-p)^j}{j!}T_{11-j}(x)
                   -12p^9-p^{11}=0,                                    \tag{3}
$$

where $T_k(\cos\theta)=\cos(k\theta)$. All eleven roots of $P_p$ must be real in $[-1,1]$ counting multiplicities. Indeed each root pulls back under $x=(z+1/z)/2$ to two roots with multiplicity, including at the endpoints.

For $p=\sqrt{12}$ write $\lambda=\exp(2i\eta)$. Complex conjugation of the roots corresponds to reflection of the times and preserves all tests. After this symmetry and choice of square root, $c=\cos\eta,d=\sin\eta$ are nonnegative. Multiply as above with the additional factor $\exp(-i\eta)$. The equation is

$$
 24\cdot10!\sum_{j=0}^{10}\frac{(-p)^j}{j!}
 [c\cos((11-j)\theta)+d\sin((11-j)\theta)]-24p^9 c=0.             \tag{4}
$$

By homogeneity we take $(c,d)=(1,h)$ or $(h,1)$ for $0\le h\le1$. This covers all possible phases.

## 3. Certified covering of the remaining parameters

The rest is a finite proof. Run `python3 -I -B check.py` in this directory with Python 3.9 or later. Do not turn off assertions. Only integer and rational arithmetic is used. The input files are untrusted witnesses. Every sign, adjacency and endpoint is checked. In particular, a failed search for roots is never used to exclude a parameter.

**Large real parameters.** For a real-rooted polynomial, $(P')^2-PP''\ge0$ everywhere by the logarithmic derivative and continuity. Each line of `high.txt` gives $a,b,x$ such that this expression for (3), evaluated at rational $x$ and differentiated in $x$, is strictly negative throughout $p\in[a,b]$. The 12 intervals cover $[476231/100000,57/5]$. The routine `test` obtains the coefficients by the Chebyshev recursion and its first two derivatives. The sign test `bern` substitutes $p=a+(b-a)s$. For monomial coefficients $v_j$ at degree at most $n$, the degree-$n$ Bernstein coefficients are $\sum_{j\le k}v_j\binom{k}{j}/\binom{n}{j}$. Negative coefficients suffice by nonnegativity of the basis and partition of unity.

**Root arcs.** Each line of `cells.txt` starts with four integers `mode L U D`. The parameter fills the entire closed interval $[L/D,U/D]$. Mode 0 uses (3) with parameter $p$. Modes 1 and 2 use (4) with parameter $h$ in the chart order above. The intervals tile $[0,476231/100000]$, $[0,1]$ and $[0,1]$ respectively. The remaining pairs of signed integers give arc endpoints in units of $1/H$ turns, $H=2^{30}$. They are sorted, disjoint and contained in an interval shorter than one turn.

For the two charts, opposite signs at the endpoints of each of 22 arcs locate all roots by degree. For mode 0 the usual row contains eleven arcs in $(0,1/2)$ turns, each with a sign change. Reflection supplies the other eleven. There is one exceptional row containing ten arcs. In the third arc the cosine decreases through the entire interval $[0.8185,0.819]$. For each of these two rational endpoints $x$, `variations` certifies the signs of all coefficients of $P_p(x+X)$ by the Bernstein test in $p$. The number of variations at the first endpoint exceeds that at the second by two. Under the necessary real-rootedness assumption, Descartes' rule counts the positive roots exactly. Indeed applying the rule to $X$ and $-X$ gives upper bounds whose sum is at most the degree and all roots are real and nonzero. Thus the third arc contains two roots counting multiplicity, even at a collision. Nine ordinary sign changes complete the eleven. This reasoning also covers the possibility that some parameters in a row are already infeasible.

**Rounding and uniform signs.** Set $S=10^{24}$. All integer cosine and sine readings used in the proof have absolute error less than 100 in units of $1/S$. The program brackets $\pi$ by Machin's identity and alternating series, reduces the argument exactly to a quadrant and floors it at scale $S$. The angle error is below $2/S$ and the error in its floored square below $8/S$. Horner evaluation of the even Taylor series through degree 32 has remainder at most $1.58^{34}/34!<1/S$. For an explicit rounding bound, each exact inner factor in the nested evaluation is in $[0,1]$ before the final degree-two update. The error at step $k=32,30,\ldots,2$ in scaled units is at most
$$
 1+\frac{8}{k(k-1)}+\frac{2.5}{k(k-1)}\,\text{(previous error)}.
$$
It stays below 3 through $k=4$ and below 9 at the last step. Sines are obtained by a quarter turn.

In mode 0, `sign_test` expands (3) in the variable $y\in[-1,1]$ with $p=(L+U+(U-L)y)/(2D)$, multiplying by $S(2D)^{11}$. It compares the constant term to the sum of absolute nonconstant coefficients plus the uniform error obtained by replacing each trigonometric error by 100 and $p$ by $U/D$. In the two other modes, the expression is affine in $h$. Test both endpoints after clearing $DS^2$. For $p^j=12^{\lfloor j/2\rfloor}$ times 1 or $\sqrt{12}$, the extra factor is stored at scale $S$ with error below one by integer square root. Multiplying it by a trigonometric value costs at most $4(100+5)S$ scaled units before the integer power of 12, since $\sqrt{12}<4$. The constant term $-24p^9 c$ is handled separately. The bound used in the code includes both coordinates. All endpoint signs used are strict.

## 4. All lifts, including wraps and repeated times

Let the 22 arcs be $[a_j,b_j]$ in grid units, writing the double arc twice and ordering roots inside a repeated arc by true phase. Any earliest visit has some index $r$. Arrange the other representatives cyclically, adding one turn to indices $j<r$. If phases coincide, order the coincident indices with the earliest copy first. Every visit then uses this representative or one additional turn, since the span is less than two turns. An extra turn is retained whenever
$$
 5(a_j+H\mathbf1_{j<r}+H-b_r)\le 8H .
$$
Discarding an extra turn outside this test is safe even if the first and current root move to opposite extremes. The routine can even allow a spurious extra turn for the anchor.

Center at $w=a_r+\lfloor4H/5\rfloor$. Every true centered weight in a feasible lift has magnitude at most $H$. To make this explicit the verifier checks $5(b_j-a_j)<H-5$ for every bracket. Centering preserves the four drift sums by the corresponding unweighted equations in (1). Let $m_j=\lfloor(a_j+b_j)/2\rfloor$ and $\delta_j=b_j-m_j$. At order $k$ the change in each sine or cosine from replacing a root by its midpoint is at most $7k\delta_j/H$ since $2\pi<7$. Thus either real coordinate of a centered weighted sum at scale $S$ has uncertainty at most

$$
 (1+7k)S\sum_j\delta_j+22H\cdot100 .                                \tag{5}
$$

The midpoint weights start at $m_j+H\mathbf1_{j<r}-w$. Each allowed extra turn adds $H$ times the same eight-dimensional trigonometric vector, for orders $4,5,7,8$. The verifier splits these optional vectors into two lists and forms all subset sums of each. For each first-half sum, a bit set records the eligible second-half subsets. Sorting by each coordinate and subtracting prefix masks by XOR implements the closed interval allowed by (5). A bit survives exactly when all eight coordinate tests hold for the same subset. No bit survives for any first index in any cell.

The check returns 145 real cells, 32 in each remaining chart and 4598 first-index exclusions. Together with the cyclotomic argument this completes the exclusion of 22 visits.

## 5. Limit of this argument

For 23 visits, $p=0$ would force a regular 23-gon by (2) and reciprocity. Even a single drift condition at order 4 fails by the same residue argument modulo 23. For $p>0$, write $d=p^{12}/(12\cdot10!)$ and now $\lambda=a_{23}$. The middle relation becomes $p a_{11}-d=\lambda\overline{a_{11}}$, hence $(p^2-1)a_{11}=d(p+\lambda)$. At $p=1$ it requires $\lambda=-1$ and $\Re a_{11}=d/2$. Elsewhere there are two real parameters before imposing root and lift constraints. The one-dimensional certificate above does not cover that space. Feasibility for 23 through 27 remains open here.

