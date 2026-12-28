# Equal trace distances for two qutrits: an adjugate constraint and an upper bound of 0.81

## 1. Two results

Let the nine states be an arbitrary complex orthonormal basis of $\mathbb C^3\otimes\mathbb C^3$ as in [PC-91223](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91223). Require **all 72** within-side distances of the reduced states to equal the same $L$, with distance equal to half the trace norm.

**Theorem 1.** Necessarily $L<81/100$. This is partial progress on the two-qutrit case of [Czartowski and Życzkowski, Eq. (6) and Conjecture 3](https://arxiv.org/pdf/2010.14868). The interval still open above the attained $4/(3\sqrt3)$ is reduced from the one with upper endpoint $0.82$ in [Yu, #11630](https://github.com/OpenRSI-Foundation/physics-commons/issues/11630). We use that submission's purity, frame and polar ideas. The proof adds a collective adjugate inequality, keeps the smaller spectral extremum in bounding the overlaps, and certifies the resulting scalar inequality with rational vertex evaluations and second derivative bounds.

**Theorem 2.** In the three cyclic triples class specified in §8 the sharp answer is $4/(3\sqrt3)$, allowing arbitrary diagonal unitary mixing and unequal Schmidt weights. The proof even bounds the minimum of the nine within-triple distances on one side. No assumption from that class enters Theorem 1.

## 2. Basic constraints

For a contradiction take $L\ge0.81$. One side at a time, write $R_i$ for its nine density matrices. Their sum is $3I$. The two sides have the same individual spectra $\lambda_i\ge\mu_i\ge\nu_i$, purities $p_i$ and total purity $P=\sum_i p_i$. For distinct $i,j$ put $t_{ij}=\operatorname{tr}(R_i R_j)$. As noted in [Yu, §§1 and 4](https://github.com/hmyuuu/OP/blob/2b7d4de5adf720f77fe3c7d942dd14aae47bd9ab/problems/pc-091223-two-qutrit-ejm/proof.md), the difference has eigenvalues up to sign
$$
 L,\quad -n,\quad -(L-n),\qquad 0\le n\le L/2 .
$$
Call the index with positive leading eigenvalue after orienting the difference the winner. Set $g_{ij}=n(L-n)$, $g_{ii}=0$. These variables, $t$, and the winner can differ on the two sides. We have
$$
 |\det(R_i-R_j)|=L g_{ij},\qquad
 t_{ij}=(p_i+p_j)/2-L^2+g_{ij}.
$$
Summing using completeness gives
$$
 \sum_{j\ne i} C_{ij}(g_{ij})=0,\qquad
 C_{ij}(g)=\frac{5p_i-3}{8}+\frac{p_j}2-L^2+g,\qquad P\le3+8L^2. \tag{1}
$$
Some off-diagonal $t_{ij}\ge1/4$ since $P\le9$. Trace distance is at most $\sqrt{1-t_{ij}}$ (purify, apply the pure-state formula and use $\|\sqrt{R_i}\sqrt{R_j}\|_1^2\ge t_{ij}$). Hence $L\le\sqrt3/2<0.867$.

For each index set $e_i=(1-\sqrt{2p_i-1})/2$. Here are bounds proving this is well-defined and small. With a uniform upper bound $G$ on the defects, (1) gives $p_i\ge(1.5+4L^2-8G)/4.5$. Start with $G=L^2/4$ to get $p_i>1/2$. Then $\lambda_i\ge p_i>1/2$ and $p_i\le\lambda_i^2+(1-\lambda_i)^2$ gives $1-\lambda_i\le e_i$. The second eigenvalue $n$ of the reverse difference is at most the loser's $\mu$ by matrix order. Given a bound $E\le0.405$ on $e_i$, we can thus use $G=E(L-E)$. Each purity bound is weakest at $L=0.81$. Forty elementary substitutions in [check.py](check.py) give $e_i\le C=0.16$. With $e=e_i$,
$$
 l=1-e\le\lambda_i\le a=l+\frac{e^2}{4-6e}.
$$
Indeed for $\eta=1-\lambda_i$, $p_i\ge1-2\eta+3\eta^2/2$, giving $(e-\eta)(2-3(e+\eta)/2)\le e^2/2$.

## 3. A bound coupling the pairwise defects

For the rest of the argument on any unordered pair use the ordering $e=e_i\le d=e_j$, $p=p_i,\ q=p_j$, and write $m=1-d,\ b=m+d^2/(4-6d)$. This ordering is independent of the winner. Put
$$
 t_0=(p+q)/2-L^2,\qquad S=L+(p-q)/4,\qquad
 r=(p-q)(1-t_0)/4+d^2/4,\qquad B=L^2+\tfrac72 C(L-C).
$$
In sums over ordered pairs use these sorted variables for symmetric quantities. Define
$$
 u=e(1-e)/2,\qquad E(e)=\tfrac12 e^2(1-e-u)^2+\tfrac32 (ue)^2 .
$$
On **each** side,
$$
 \sum_{i\ne j}\left\{\frac{B}{4}[E(e)+E(d)]-(Sg_{ij}-r)_+^2\right\}\ge0 . \tag{2}
$$

To prove (2), let $D_i=\operatorname{adj} R_i-u(I-R_i)$ with $u=(1-p_i)/4$. It is traceless. In the eigenbasis, its first entry is $\mu_i\nu_i-u\eta\in[-u e,0]$, since $\mu_i\nu_i\le\eta^2/4$ and $u\ge\eta/4$. The absolute difference of the other two entries is $(\lambda_i-u)|\mu_i-\nu_i|$, bounded by $(1-e-u)e$ since $\eta(1-\eta-u)$ increases up to $e$. Hence $\operatorname{tr}D_i^2\le E(e)$.

Expanding the determinant of a difference of three-by-three matrices gives
$$
 Lg_{ij}\le |\operatorname{tr}(D_iR_j)-\operatorname{tr}(D_jR_i)|
       +(p-q)(1-t_{ij})/4+d^2/4.
$$
Indeed the two determinant terms are subtracted and each lies in $[0,d^2/4]$. Move the part containing $g_{ij}$ to the left. Squaring the positive part and summing costs at most $4\sum_{ij}|\operatorname{tr}(D_i R_j)|^2$.

For the centered matrices $R_i-I/3$, the Gram matrix is $\Pi(L^2 I+g)\Pi$, with $\Pi$ orthogonal projection off constants, by double centering the distance identity. On a zero-sum real unit vector $z$, the sum of $z_i z_j$ over ordered distinct pairs of equal sign is $\|z\|_1^2/2-1\le7/2$. Thus the Gram norm is at most $B$. Apply the resulting frame bound to each $D_i$. Since each index occurs eight times in either position, $4B\sum_i E(e_i)$ is the sum of the first terms in (2).
## 4. The losing eigenvalue also constrains the overlap

On one side put $x=|\langle a_i,a_j\rangle|^2$ for the top eigenvectors, with projectors $P_i,P_j$. Define
$$
 U=\max\left(0,\frac{(a-L)(L+m-e)}{(a-e)m}-\tfrac14,
                 \frac{(b-L)(L+l-d)}{(b-d)l}-\tfrac14\right).
$$
If $i$ wins, the matrix $H=R_i-R_j$ satisfies
$$
 H\preceq (a-e)P_i+eI-mP_j .
$$
On the span of the two lines the maximum on the right must be at least $L$ and its smaller eigenvalue is at most $e$. Taking the determinant after subtracting $LI$ gives $x\le (a-L)(L+m-e)/((a-e)m)$. Use an extra perpendicular direction for coincident lines. Reversing the indices covers the other orientation, so $x-1/4\le U$.

For the loser $j$ we have $R_j-R_i\preceq(L-n)I$ and $R_j-R_i\succeq mP_j-(a-e)P_i-eI$. The determinant condition now gives
$$
 x\ge\frac{(m-L+n-e)(L-n+a)}{m(a-e)}
 \ \ge\ z+y g,\quad
 z=\frac{(m-L-e)(L+a)}{m(a-e)},\qquad
 y=\frac{2+(a-m+e)/L}{m(a-e)} .
$$
For the second inequality expand the numerator as its constant term plus $g+(L+a-m+e)n$ and use $n\ge g/L$. For the other orientation interchange $(l,e,a)$ with $(m,d,b)$. Denote the two pairs so obtained by $\mathcal Z$. Set
$$
 H_0(g)=\max\left(0,\ \max_{(z,y)\in\mathcal Z} (1/4-z-yg)\right).
$$
On the two sides write $g_A,g_B$ for the separate defects and $x_A,x_B$ for the overlaps. Consequently
$$
 (x_A-\tfrac14)(x_B-\tfrac14)\ge -R,\qquad
 R=U\max(H_0(g_A),H_0(g_B)). \tag{3}
$$
Only products with opposite signs need a penalty. In §7 we verify $U H_0(0)<0.024$ over the full parameter box of interest, so $0\le R<0.024$.

## 5. Polar inequality with a one-sided cost

Choose a top Schmidt product vector for each state, with phase giving overlap $\sqrt{\lambda_i}$. Their Gram matrix $\Gamma$ has unit diagonal with $|\Gamma_{ij}|^2=x_A x_B$. Polar duality against the given orthonormal basis gives $\sum_i\sqrt{\lambda_i}\le\operatorname{tr}\sqrt{\Gamma}$. On either side $\sum_{i\ne j}x_{ij}\ge18$ by taking the trace of the square of the sum of the top projectors. Expanding (3) thus gives
$$
 \operatorname{tr}\Gamma^2-9\ \ge T=9/2-\sum_{i\ne j} R .
$$
For $0<T\le9/2$, put $v=\sqrt{T/72}$. Then
$$
 \operatorname{tr}\sqrt\Gamma\le A(T)=8\sqrt{1-v}+\sqrt{1+8v}.
$$
For completeness, mixing the eigenvalues toward 1 until the second moment is $9+T$ increases the sum of square roots. At that moment the quadratic interpolant to $\sqrt{x}$ tangent at $1-v$ and also matching at $1+8v$ majorizes the square root on $[0,1+8v]$ by the sign of the third derivative and the Hermite remainder (continuity at zero). No eigenvalue exceeds $1+8v$ by Cauchy–Schwarz on the other eight. Summing the quadratic therefore gives the value at the matching nine-point spectrum. This is another proof of the needed polar envelope of Yu.

Here $0.195<v\le1/4$. With $r_1=\sqrt{1-v},r_2=\sqrt{1+8v}$, $|A'(T)|=1/(4r_1r_2(r_1+r_2))\le K=0.07$ by the rational bound in the checker. Since $A(9/2)=5\sqrt3$,
$$
 0\le\sum_{i\ne j}\left(\frac{5\sqrt3}{72}-
     \frac{\sqrt l+\sqrt m}{16}+KR\right). \tag{4}
$$

## 6. A three-variable contradiction

Take $W=1.02$ and $f(e)=0.108+10(L-0.81)+0.524z_0-0.332z_0^2+0.168z_0^3$ where $z_0=10(e-0.075)$. These are rational certificate choices. Average (2) over the sides and multiply by $W$. Add this to (4) and add the zero in (1) multiplied by $f(e_i)$, again averaged over sides. Symmetrize over $i,j$. The resulting sum is nonnegative. Its summand equals
$$
 V+\tfrac12\sum_{g=g_A,g_B}\left[h g-W(Sg-r)_+^2\right]+ KR,\qquad
 h=(f(e)+f(d))/2, \tag{5}
$$
where the two values are counted with multiplicity and
$$
 V=\frac{5\sqrt3}{72}-\frac{\sqrt l+\sqrt m}{16}
  +\frac{WB}{4}(E(e)+E(d))
  +\frac{f(e)C_{ij}(0)+f(d)C_{ji}(0)}{2}.
$$
Both defects are in $[0,d(L-d)]$. For a real $j$ write
$$
 A_j=\max_{0\le g\le d(L-d)}\{jg-W(Sg-r)_+^2\}.
$$
For $j>0$ evaluate at $(r+j/(2WS))/S$ clipped to that interval. For $j\le0$ use the upper bound zero, exact if $r\ge0$. The two independent maximizations give the following upper bound for (5):
$$
 V+\frac12\left[A_h+\max\left(A_h,\
 \max_{(z,y)\in\mathcal Z}\{2KU(1/4-z)+A_{h-2KUy}\}\right)\right]. \tag{6}
$$
The checker bounds the supremum in (5) strictly below zero everywhere by interpolation, using (6) at vertices. This contradiction proves Theorem 1.

## 7. The rational certificate

Run [check.py](check.py) with Python 3.9 or newer, assertions enabled. There are no input files. Its two tests on $0\le e\le d\le0.16,\ 0.81\le L\le0.867$ are strict negativity of the maximum in (5) and $UH_0(0)<0.024$. The latter justifies (4) independently of (5). All constants are rational. Bounds on radicals use integer square roots.

Here is a detailed justification of the interpolation. Fix any two numbers in $[0,1]$ and write each $g$ as its number times $d(L-d)$. Along each coordinate the summand in (5) has second derivative bounded below by $-M$ on smooth pieces, with only upward derivative jumps. The squared positive part is continuously differentiable. The cost in (3) is a product of two nonnegative maxima of smooth functions. Each maximum has only upward jumps in its derivative, so the product does too. All pieces have finitely many switches along any line by algebraicity. The same reasoning holds for $U H_0(0)$. Adding $Mx^2/2$ makes a function convex in that coordinate. Hence the error above linear interpolation is at most $M(\Delta x)^2/8$. Add these errors for the three coordinates and use the largest vertex bound. Equivalently take the supremum over the two fixed numbers after the bound. This works even in boxes extending across $e=d$ by keeping the formulas in the displayed order on the entire box. The upper bound for $j\le0$ at such vertices still applies.

The class Bound propagates absolute bounds for value, first and second derivative by the product and reciprocal rules. Negation preserves all three. The method cap only sharpens a value bound. A coordinate variable is seeded with derivative one, the other two with zero. In particular:

* $u'= (1-2e)/2$ and $u''=-1$ in its own variable. Both $a,b$ lie in $[0.84,1]$, consequently $a-e,b-d\ge0.68$. The absolute values of $a-L,l-L-d$ and their exchanged versions are at most $0.19$.
* $|t_0|\le0.35$, $|1-t_0|\le1.03$, $|p-q|\le2C(1-C)$, $0\le g\le C(0.867-C)$, so $|Sg-r|<0.22$ and $|C_{ij}(g)|<0.48$. The bound on the smooth penalty square covers also the zero branch.
* An active upper excess has magnitude at most $0.19(1+0.867)/(0.84\cdot0.68)<0.63$. An active lower deficit is at most $1/4+0.19(1+0.867)/(0.84\cdot0.68)<1$, since $y>0$. The square-root term costs less than $1/16$ in each pure second derivative.
* The routine curvature evaluates these bounds for both orientations before taking maxima. Subdivision in test discards only boxes wholly outside the triangle. It uses the clipped formula for the vertex maxima and accepts only boxes satisfying both inequalities with the interpolation penalties included. The stored [output](check_output.txt) gives the counts. No floating-point search is part of the certificate.
## 8. A sharp result for three cyclic triples

Identify a ket with its $3\times3$ coefficient matrix in local orthonormal bases. For each $i=1,2,3$ let $j,k$ be its two cyclic successors. Consider the three matrices
$$
 X_{i,s}=\operatorname{diag}(D_i)+\omega^s u_i\,|j\rangle\langle k|
                   +\omega^{-s} v_i\,|k\rangle\langle j|,\qquad
 s=0,1,2,\quad\omega=e^{2\pi i/3}.
$$
The diagonal vectors $D_i$ and both off-diagonal entries are arbitrary complex data subject to the nine matrices forming an orthonormal basis. Local changes of coordinates and individual overall phases are immaterial. This class includes the attaining example and allows different spectra, for example by using a general unitary in the next paragraph.

The three-point Fourier transform of a triple shows that $\|D_i\|^2=|u_i|^2=|v_i|^2=1/3$. Distinct triples have disjoint off-diagonal positions. Hence the matrix $A$ of columns $\sqrt3 D_i$ is unitary. Within one triple $X_{i,s}X_{i,s}^\dagger$ has fixed diagonal and its only possible off-diagonal pair rotates by $\omega^s$. The trace distance between two different members on this side is
$$
 \sqrt3\, |(D_i)_j\bar v_i+u_i\overline{(D_i)_k}|
 \ \le\ \frac{|A_{ji}|+|A_{ki}|}{\sqrt3}.
$$
The sum of the six off-diagonal absolute values of a unitary of order three is at most four. Indeed choose a matrix $F$ with zero diagonal and matching unit phases elsewhere (arbitrary at zeros). The sum is bounded by $\|F\|_1$ via trace duality. Diagonal unitary multiplications on either side put $F$ into the form $P+\zeta P^*$, where $P$ is the cyclic permutation and $|\zeta|=1$. To see this, normalize the three entries on $P$ to one by row phases and factor out $P$ on the left. The remaining matrix is $I$ plus a weighted three-cycle. Conjugating by diagonal phases makes its three weights equal to a cube root of their product. Multiply back by $P$. The trace norm is $\sum_{j=0}^2 |1+\zeta\omega^j|$. With $\zeta=e^{2it}$ this is $2\sum_{j=0}^2|\cos(t+j\pi/3)|\le4$: of the eight signed sums of the three unit directions each has magnitude zero or two. At least one triple therefore has distance at most $4/(3\sqrt3)$.

For equality take the cyclic shifts of $(1,-\omega^s,0)^t/\sqrt2$ and their projectors $P_{i,s}$. They have pairwise squared overlaps $1/4$ and $(6P_{i,s}-I)/(3\sqrt3)$ form the stated triples up to relabelling $s$. They are orthonormal by direct trace and the two marginals are $(24P_{i,s}+I)/27$ and its transpose. Each distance is $(24/27)\sqrt{1-1/4}$. This is the known attaining construction. The matching upper bound here uses the displayed support and cyclic phases. General bases need not admit them.
