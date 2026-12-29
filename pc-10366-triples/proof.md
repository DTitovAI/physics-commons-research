# A three-point improvement for the 3D Riesz jellium energy

**Partial result for [PC-10366](https://openrsi.foundation/openrsi-physics/commons/p/PC-010366/).** At unit density, let $e_s=W/(2c_{3,s})$ in the field convention of [Petrache and Serfaty](https://arxiv.org/abs/1409.7534), with unordered pairs and the neutralizing background. Put $E_s=\Gamma(s/2)\pi^{-s/2}e_s$, $m_s=\inf E_s$. Let $X_s$ be unit-covolume BCC below $3/2$, FCC above $3/2$ and either one at equality.

**Theorem.** For the unrestricted infimum and every $1\le s<3$,

$$
0\le E_s(X_s)-m_s < 0.003845,\qquad
E_s(X_s)-m_s < 0.0029995\,|E_s(X_s)|.
$$

In particular $m_1\ge-1.4480345987090102$. The relative estimate is invariant under the positive rescaling back to $W$. The bounds allow an unknown configuration to beat the proposed crystal. Neither global optimality nor the proposed transition has been established.

This improves [#12288](https://github.com/OpenRSI-Foundation/physics-commons/issues/12288), whose corresponding thresholds were $0.003917$, $0.00306$ and $-1.4481057187090102$. The precise increment over the old **certificate** is $0.00007118$ in the common uniform lower bound construction, and $0.00007112$ at the Coulomb endpoint. No improvement of the true ground state is asserted.

The idea is to charge the unavoidable overlaps of balls to the energy. Pairs near a zero of the two-point remainder cannot pay their own overlap cost. Around every center, a positive matrix on directions and lengths transfers this cost to opposite sides of triangles. A geometric bound on the number of common centers controls how often we charge a given side. For the wider three-point approach to sphere packing see [Cohn, de Laat and Salmon](https://arxiv.org/abs/2206.15373). Here the cost of each triangle is bounded by a distance-dependent energy budget, which may be positive even for widely separated points.

## 1. Input and target

We include the [two-point proof](../pc-10366/proof.md) and its exact checks in the same tree. Only §§1–5 are needed. The normalization, decomposition and passage to the unrestricted infimum are in its §2. In particular, by the periodic approximation of the infimum we can work on a torus with $N$ distinct points, volume $N$ and arbitrary basis. Enlarge the period by an integer factor so that its shortest nonzero vector exceeds $4\cdot1.186$. All local distances below are Euclidean on the corresponding lifts.

Put $a=s/2$, $b=3/2-a$, $\delta=|a-3/4|$ and $h_s=1/s+1/(3-s)$. In the notation of (5) of the two-point proof, set

$$
H_s(r)=10^6 e^{-x}(U_a(x)-P_a(x)+Q_b(x)),\qquad x=\pi r^2.
$$

Both remainders in (5) are nonnegative. Dropping the reciprocal term, and counting each unordered off-diagonal pair once, gives

$$
10^6(E_s+h_s-B(\delta))\ \ge\
N^{-1}\sum_{i<j,\ r_{ij}\le 2.372} H_s(r_{ij}).
\tag{1}
$$

Here the sum uses the shortest distance modulo the enlarged period. The factor $1/2$ in (5) cancels the two orders. We will prove that the sum on the right before division by $N$ exceeds $71.52N$. This replaces the former $0.34N$ estimate ($0.40N$ for Coulomb), without adding it a second time.

## 2. A common radial budget

Here and in the checks, a terminating decimal is an exact rational. The following bound avoids sampling the exponent. For the polynomials of §3 of the two-point proof use the pole with $h=0$ and write

$$
f_x(t)=R_0(x,t)/((x+t)D(t)),\quad
g_x(t)=S_0(x,t)/D(t),\quad p(x)=x(f_x(0)+g_x(0)).
$$

Thus $p$ is a polynomial. On the intervals $[2,3]$, $[3,3.14]$, $[3.14,6]$, $[6,18]$ respectively, use $k=0.68,0.81,0.83,0.81$. The [radial certificate](radial.py) proves that $p$ is positive and nondecreasing on $[2,18]$ and

$$
f_x(t)\ge f_x(0)-2(1-k)p(x)t/x,\qquad
g_x(t)\ge g_x(0)-(1-k)p(x)t/x\qquad(t\ge0).
\tag{2}
$$

For the first inequality multiply by $x(x+t)D(t)$ and for the second by $xD(t)$. Check that every coefficient in $t$ is nonnegative over the indicated interval in $x$. For each coefficient shift the left endpoint to zero and map the interval to the positive half-line as in [certificate.py](../pc-10366/certificate.py). A residual highest term is nonnegative by the sign of $p$ and the leading denominator coefficient. For monotonicity check $p'$ and evaluate $p(2)$.

When $a\le1$, the averaged pole parameters have means $1-a$ and $1-b$ by §4 of the earlier proof. Since $2(1-a)+(1-b)=3/2-a\le1$, (2) gives

$$
H_s(r)\ge 10^6 k e^{-x} W_0(x)p(x)/x,\qquad W_0(x)=\prod_{i=1}^9(x-z_i)^2 .
\tag{3}
$$

When $a>1$, keep only the pole at zero for the first term, using nonnegativity of the extra remainder in §4. The other mean $1-b$ is at most one, so (3) still holds.

For $0<r<1$ we have **$H_s(r)>2700$**. For $x\le2$ use the earlier bound $68000(4.097-x)^2/61$. For $2\le x\le\pi$ use (3) on cells of width at most $0.001$, breaking also at $3.14$. On any $[l,u]\subset[2,18]$ use the smallest applicable $k$, $p(l)/u$, the square of the distance of each node to the cell, and a lower bound for $e^{-u}$ obtained from $(1-u/2^{32})^{2^{32}}$ by rounding down during squaring. The same cell rule applies below for $1\le r\le2.372$.

## 3. Geometry of the surviving points

While two points are less than one apart, discard one and charge their edge. No edge is charged twice. If $n$ points survive, this gives at least $2700(N-n)$ from distinct pairs outside the surviving set.

Place balls of radius $R=0.675$ about the survivors, with volume $V=4\pi R^3/3$. For pairs of survivors write

$$
C(r)=\frac{\pi}{12}(4R+r)(2R-r)_+^2,\qquad
\sum_{i<j} C(r_{ij})\ge nV-N .
\tag{4}
$$

Indeed $C$ is the common volume of two balls, by adding two spherical caps. Integrate $\binom{k}{2}\ge k-1$ for the integer number $k$ covering a point of the torus. The volume on the right is still the original $N$.

Put $T=1.098$, $U=1.186$. For a fixed pair of survivors at distance $r$, consider centers among the other survivors whose distances to both lie in $[T,U]$. Upper bounds $m(r)$ on their number are successively **6, 5, 4, 3, 2, 1** on the six intervals cut out by

$$
1,\quad 1.32,\quad 1.68,\quad 1.92,\quad 2.08,\quad 2.16,\quad 2.372 .
$$

Both adjacent estimates hold at a common endpoint. Beyond $2U$ there are no centers. The lifts about the two endpoints agree by the period bound.

To see the count, put the two endpoints at heights $\pm r/2$ on the axis. Subtract squared distances to bound a center's height in magnitude by $Z/2$, where $Z=(U^2-T^2)/r$. Its squared transverse radius is at most $\rho^2=U^2-r^2/4$. As $Z\le r$, the nearer endpoint also gives the lower bound $T^2-r^2/4$ on the squared radius. Among $m+1$ centers two projected angles differ by at most $2\pi/(m+1)$, with an arbitrary angle allowed on the axis. The transverse squared separation is convex in each radius separately, hence maximized at a corner of the radius rectangle.

For $m\le5$ use $[0,\rho]$ for both radii. The transverse bound is $K\rho^2$ with $K=1,1.40,2,3,4$ in order for $m=5,4,3,2,1$. For $m=6$ the radii lie in $[0.87,\rho]$ with $\rho<1.08$ and $\cos(2\pi/7)>0.62$. Equal radii give at most $0.76\rho^2$. For the mixed corner use $0.87^2+1.08^2-2(0.62)(0.87)(1.08)$, since that expression increases in the larger radius. In each interval the resulting upper bound plus $Z^2$ is strictly less than one even at the left endpoint. This contradicts the separation of survivors.

## 4. Local positive kernels and the sum over pairs

For a length $d$ set $u(d)=(d-1.142)/0.04$ and $w(d)=(1-u(d)^2/1.21)_+$. Write $P_j^{\rm Leg}$ for the Legendre polynomial with value one at one. Define

$$
F(t,u,v)=\sum_{j=0}^{16} [A_j+B_j(u+v)+C_j uv]P_j^{\rm Leg}(t).
$$

Use the following integer triples divided by $10^6$. Unlisted rows are zero.

| $j$ | $10^6 A_j$ | $10^6 B_j$ | $10^6 C_j$ |
|---:|---:|---:|---:|
|0|9236670|0|0|
|1|11625112|1614536|1167291|
|2|365899|548847|823272|
|3|8690508|-1502277|375570|
|4|23576539|-2883895|720975|
|5|19336558|-863956|215990|
|8|13307662|1059633|264909|
|9|13667422|4044149|1324685|
|10|1464355|686536|331858|
|15|2701984|1690385|1099739|
|16|2027317|2027316|2027317|

Let $L=A_0$, $\alpha=2555.3026$, and

$$
D(r)=\alpha C(r)+w(r)^2 F(1,u(r),u(r))-24Lw(r).
$$

**Triangle certificate.** For every $1\le r\le 2U$ and $d,e\in[T,U]$ satisfying $|d-e|\le r\le d+e$, set $t=(d^2+e^2-r^2)/(2de)$. Then

$$
D(r)+m(r)w(d)w(e)\max(0,F(t,u(d),u(e)))\le H_s(r).
\tag{5}
$$

In particular $D(r)\le H_s(r)$ even if there is no center. Take $d=e=U$. For $r>2U$, $D(r)=0$. Section 5 gives the finite proof of (5).

Fix a center $i$ and write $W_i=\sum_{j\ne i}w(r_{ij})$, summing over survivors. Only neighbors in the shell matter. The matrix with entries $P_\ell^{\rm Leg}(\omega_j\cdot\omega_k)$ on their unit directions is positive semidefinite by the spherical harmonic addition theorem. Each coefficient matrix with rows $(A_\ell,B_\ell)$ and $(B_\ell,C_\ell)$ is positive semidefinite by direct determinant checks. Tensoring the two Gram representations and retaining the constant harmonic gives

$$
\sum_{j,k\ne i} w(r_{ij})w(r_{ik})
 F(\omega_j\cdot\omega_k,u(r_{ij}),u(r_{ik}))
 \ \ge\ L W_i^2\ \ge\ L(24 W_i-144).
\tag{6}
$$

Sum over centers and divide by two. Each unordered pair contributes its diagonal weight $w^2F(1,u,u)$ once. Each distinct pair of neighbors contributes once per common center. By (5) the sum of those off-diagonal terms for that pair is at most $H_s(r)-D(r)$, since there are at most $m(r)$ terms and each positive part is bounded by this budget divided by $m(r)$. Also $\sum_i W_i=2\sum_{i<j}w(r_{ij})$. Cancelling the linear and diagonal terms therefore gives

$$
\sum_{i<j\ {\rm surviving},\ r_{ij}\le 2U} H_s(r_{ij})
\ \ge\ \alpha\sum_{i<j\ {\rm surviving}} C(r_{ij})-72L n .
$$

Use $V_0=4(3.14159265358)R^3/3<V$ and $J=\alpha(V_0-1)-72L$. Direct rational calculation gives $J>71.52$ and $\alpha+J<2700$. Combining (4) with the preceding estimate and adding the discarded edges yields a total of at least

$$
2700(N-n)+\alpha(nV_0-N)-72Ln
=JN+(2700-\alpha-J)(N-n)>71.52N .
$$

This holds for all $n$, including $n=1$. It uses no asserted minimum separation of an energy minimizer.

## 5. Proof of the continuous triangle certificate

The following describes the complete rational subdivision test in [angles.py](angles.py). It verifies upper bounds over closed boxes, including degeneracies. The test needs no optimization software.

1. **Radial budget.** For $r\in[l,h]$ enclose $x$ by $[3.14159265358l^2,3.14159265360h^2]$ and use §2. The two constants bounding $\pi$ follow from alternating sums in Machin's identity. Bound $C$ above at $l$ with the upper value of $\pi$. Bound $F(1,u,u)$ above by $d_*$ using the ranges of $u$ and $u^2$ separately. It is nonnegative by the Gram property. Maximize the convex quadratic $d_* w^2-24Lw$ at the two extremes of the weight interval. Subtract the two upper estimates from the lower estimate of $H_s$ and round the budget down to a multiple of $10^{-6}$.

2. **Domain.** Write $z=(u(d)+u(e))/2$, $q=((u(d)-u(e))/2)^2$ and $A=1.142+0.04z$. The parameter rectangle starts with $|z|\le1.1$, $0\le q\le1.21$ and one radial interval from §3. Restrict it by $r\le2A$ and $q\le(1.1-|z|)^2$, rounding outward. The remaining triangle inequality is automatic since $U-T<1$. The identity

$$
1+t=\frac{4A^2-r^2}{2(A^2-0.04^2 q)}
$$

gives a range by endpoint evaluation. It decreases in $r$, increases in $A$ since $r^2>4(0.04)^2 q$, and increases in $q$ for feasible $r$. A negative lower numerator can be replaced by zero. The weight product

$$
w(d)w(e)=\frac{(1.21-z^2-q)^2-4z^2q}{1.21^2}
$$

is decreasing in $z^2$ and $q$ on the feasible domain. Use the minimum of each to get an upper bound.

3. **Angular polynomial.** Write $F=F_0(t)+2z F_1(t)+(z^2-q)F_2(t)$ using the three columns in §4. For each column use a grid of step $1/16384$ on $[-1,1]$. Compute the node values by the exact Legendre recurrence. On each elementary interval bound them by their endpoint range with outward integer rounding in units $10^{-6}$, enlarged at each end by the rounded-up linear interpolation error. If the integer column is $a_j$, that error in the same units is at most

$$
\frac{\sum_j |a_j|(j-1)j(j+1)(j+2)}{64\cdot16384^2}.
$$

Indeed $|P_j^{\rm Leg}|\le1$ by the addition theorem, and $P_j'= (2j-1)P_{j-1}+P_{j-2}'$ for $j\ge2$ in Legendre notation. Twice expanding derivatives gives a nonnegative combination of Legendre polynomials, so the absolute second derivative is bounded by its value at one, $(j-1)j(j+1)(j+2)/8$ (also from the Legendre equation). The remaining factor is the linear interpolation error constant. For the required cosine range round out to grid cells, take extrema over their union and use interval products with $2z$ and $z^2-q$.

4. **Termination.** Round the nonnegative angular charge per center up to a multiple of $10^{-6}$. Accept when its product with the center count fits the radial budget. Otherwise bisect a coordinate as specified in the program. Box endpoints use a scale of $10^7$, with overlapping endpoints at each split. A failure at the finest resolution raises an exception. The [recorded run](checks.txt) finishes all six intervals. The independent polynomial calculation in [audit.py](audit.py) uses the Bernstein coefficients of $P_j^{\rm Leg}(2v-1)$, namely $(-1)^{j-i}\binom ji$ at index $i$, followed by degree elevation and midpoint subdivision. It reuses the radial calculation and box algorithm.

## 6. Uniform energy estimates and scope

Equation (1) now yields $m_s\ge B(\delta)+0.00007152-h_s$. Use [range_bound.py](range_bound.py) with the unchanged lattice and interpolation enclosures of [§5 of the two-point proof](../pc-10366/proof.md). Specifically, for $t_j=j/80$, $0\le j<60$, take

$$
b_j=\begin{cases} B_0^- & j=0,\\ 2B_j^--B_{j-1}^+ & j>0,\end{cases}
\quad
g_j=\max(A_j^+-B_j^-,A_{j+1}^+-b_j)-0.00007152 .
$$

Here $A_j^+$ denotes the upper lattice correction in that proof, distinct from the coefficients in §4 above. Convexity gives an upper chord for the lattice and a lower extended secant for $B$. Throughout a cell the magnitude of the candidate energy is bounded below by $3/(9/4-4t_j^2)-\max(A_j^+,A_{j+1}^+)>0$. Maximizing $g_j$ and the quotient by this denominator gives the respective upper bounds

$$
1201546970577/312500000000000,\qquad
114965069112813/38329297096549369 .
$$

The index 20 gives the claimed Coulomb estimate. The three-point term uses the actual centers of a configuration, so this proof does not assert an improved estimate for arbitrary relaxed two-point measures.

**Comparison.** [Eriksson, v1, 10 December 2026, Theorem 1.4(iii), p. 5](https://airr.science/papers/ARR-2026-3P8GA555VQ9X2BB2/versions/v1/ARR-2026-3P8GA555VQ9X2BB2-v1.pdf#page=5) already gives very close estimates at $s=3/2$ and $2$. On dividing the difference by the magnitude of the proposed crystal's energy, the displayed numbers there give approximately $0.305882\%$ and $0.269550\%$. The [previous certificate](../pc-10366/compare.py) gives less than $0.305512\%$ and $0.268311\%$. The present bounds are below $0.299941\%$ and $0.263383\%$ at those same exponents. These comparisons use the printed digits only. The proof is independent of them. No best-constant or priority claim is made.
