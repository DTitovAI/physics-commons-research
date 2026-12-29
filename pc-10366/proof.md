# Uniform bounds and a realizability obstruction for three-dimensional Riesz jellium

**Partial result for [PC-10366](https://openrsi.foundation/openrsi-physics/commons/p/PC-010366/).** The comparison includes arbitrarily large bases and the unrestricted infimum. Whether the predicted crystal is exactly optimal remains open.

## 1. Statements

Take unit density in three dimensions, $1\le s<3$, and count unordered pairs with potential $|x|^{-s}$. Write $e_s$ for the renormalized energy in this convention, i.e. $W/(2c_{3,s})$ with the field normalization of Petrache and Serfaty specified below. Set

$$
a=s/2,\quad b=3/2-a,\quad
E_s=\Gamma(a)\pi^{-a}e_s,\qquad G_s=E_s+1/s+1/(3-s).
$$

The factors multiplying $W$ are positive and $E_1=e_1$. Let $X_s$ be unit-density BCC below $3/2$, FCC above $3/2$, and either at equality. Let $m_s$ be the infimum of $E_s$ in the question.

**Theorem 1.** Throughout this interval,

$$
0\le E_s(X_s)-m_s<0.003917,\qquad
E_s(X_s)-m_s < 0.00306\,|E_s(X_s)|.
$$

In particular at the Coulomb endpoint,

$$
-1.4481058<m_1\le E_1(\mathrm{BCC})< -1.4442307 .
$$

The relative bound also applies to $W$ with the same choice of zero of energy. The improvement over the constant $-1.4481086$ in [Luo and Wei, v1, Proposition 2.10, (2.16)](https://arxiv.org/html/2612.23538v1#S2) is small. A closer comparison is [bochencs, PC-4731, #687](https://github.com/OpenRSI-Foundation/physics-commons/issues/687). Its [pinned proof](https://github.com/bochencs/pc4731-3d-jellium-bound/blob/7ad3e6e8c6217a2ae5e1563cca2b15f0587c05d4/Proof.md) reports $-1.4481060852971098022511106$ for thermodynamic unit-density Coulomb jellium. Our unrounded lower bound in §5 is higher by about $3.67\times10^{-7}$ in this normalization. The main point is a single certificate for the entire range, together with a quantitative limitation on its possible sharpening.

**Prior 3D pointwise bounds.** In [Lluis Eriksson, 10 December 2026, v1, Theorem 1.4(iii), p. 5](https://airr.science/papers/ARR-2026-3P8GA555VQ9X2BB2/versions/v1/ARR-2026-3P8GA555VQ9X2BB2-v1.pdf#page=5), the pairs (lower bound, crystal energy) are reported as $(-2.467826413597,-2.460300808439)$ at $s=3/2$ and $(-4.549414703841,-4.537184719086)$ at $s=2$. To compare like quantities, divide the difference by the magnitude of the crystal energy. The positive normalization factor in §1 cancels. These printed numbers give approximately $0.305882\%$ and $0.269550\%$, respectively. They already give very close estimates at those exponents.

The **pointwise** outputs of this certificate are below $0.305512\%$ and $0.268311\%$, respectively. Indeed, write $h=1/s+1/(3-s)$. At the corresponding mesh indices $j=0,20$ in §5 the ratio is at most $(A_j^+-B_j^--0.00000034)/(h-A_j^+)$. Both numerator and denominator use the upper lattice enclosure in the conservative direction. [Exact comparison](compare.py) uses Eriksson's displayed digits for context only. The contribution here is a uniform estimate across $1\le s<3$ and the obstruction below. The earlier paper's obstruction is discussed in §7.

**Theorem 2.** Let $d_s$ be the infimum of the correction $G_s$ on the relaxation defined in §2, including the entire family of short-pair inequalities there. Then

$$
0.00286<\min\{G_s(\mathrm{BCC}),G_s(\mathrm{FCC})\}-d_s
\ \le\ G_s(X_s)-d_s<0.003917.
$$

One self-Fourier measure works for every $s$. It violates an integer count constraint. The left inequality concerns the relaxation alone and gives **no positive lower bound** on the possible advantage of an actual configuration.

Both theorems use finite rational computations. Sections 3–6 specify the certificates and the accompanying short programs. The proof requires no numerical optimizer and assumes no ordering theorem for lattices.

## 2. Periodic reduction and two measures

For a lattice $P$ of covolume $n$ and distinct sites $p_1,\ldots,p_n$ modulo $P$, use the Fourier convention with kernel $\exp(-2\pi i k\cdot x)$. The autocorrelation including self mass and its transform are

$$
\mu=\frac1n\sum_{i,j=1}^n\sum_{p\in P}\delta_{p_i-p_j+p},\qquad
\nu=\widehat\mu=\sum_{k\in P^*}
\left|\frac1n\sum_j e^{2\pi i k\cdot p_j}\right|^2\delta_k .
$$

Poisson summation gives the second equality. Both measures have unit atom at zero. For $x=\pi|z|^2>0$ put

$$
U_c(x)=\int_0^\infty (1+u)^{c-1}e^{-xu}\,du .
$$

A prime omits the origin. The objective is

$$
G_s(\mu,\nu)=\frac12\int' e^{-x}U_a(x)\,d\mu(z)
             +\frac12\int' e^{-x}U_b(x)\,d\nu(z). \tag{1}
$$

Here are the normalization and limiting arguments. Use [Petrache and Serfaty, *Next order asymptotics and renormalized energy for Riesz interactions*, Propositions 1.4(4) and 1.5, (1.38)](https://arxiv.org/pdf/1409.7534#page=10). In the extension equation $c_{3,s}$ is the source strength giving trace $|z|^{-s}$ for a unit charge. Dividing the field energy by this strength gives the sum per particle of the mean-zero periodic potential at the other sites and its regular part at the source. Divide again by two. Equivalently one can fix the trace kernel directly by its singular coefficient one, avoiding any convention for the fractional Laplacian multiplier. For the periodic formulation and heat representation see also [Petrache and Serfaty, §§1–2](https://arxiv.org/pdf/1908.09714#page=3).

Indeed the scaled zero-mean trace kernel is obtained by integrating

$$
\sum_{p\in P}e^{-\pi t|z+p|^2}-t^{-3/2}/n
$$

against $t^{a-1}dt$. It has zero mean, its nonzero Fourier coefficients are proportional to $|k|^{-2b}$ by Poisson summation and its singular part is $\Gamma(a)\pi^{-a}|z|^{-s}$ by the gamma integral. Thus it has exactly the required scaling. At zero remove the self Gaussian before taking the limit. Poisson summation at small $t$ and exponential decay of the other translates at large $t$ justify this regular part, since $a,b>0$. Summing yields

$$
E_s=\frac12\int_0^\infty
 \left(\int e^{-\pi t|z|^2}\,d\mu(z)-1-t^{-3/2}\right)t^{a-1}\,dt .
$$

Split at one, use Poisson summation and invert $t$ in the lower integral. The two subtractions contribute $-1/(2a)-1/(2b)$, giving (1). A periodic minimizing sequence exists for the unrestricted field problem by the cited periodic approximation theorem. On each torus the compatible minimizing gradient has the periodic value above, and coincidences have infinite cost. Consequently a bound independent of $n,P$ and the basis passes to the unrestricted infimum. We never apply a lattice summation formula to a general nonperiodic configuration.

There is a further necessary condition. Write

$$
M(r)=\tfrac12\mu(\{z:0<|z|\le r\}),\qquad
M(r)\ge (1-\sqrt{2}/r^3)_+ \quad(r>0). \tag{2}
$$

To prove it take a large multiple of the period cell whose shortest period exceeds $2r$. With $N$ sites on this torus, the graph of pairs at distance at most $r$ has $NM(r)$ edges, without loops or repeated images. Delete an endpoint of each edge. The periodic repetition of the survivors has minimum distance greater than $r$ and density at least $1-M(r)$. The [Kepler bound](https://arxiv.org/abs/1501.02155) for spheres of radius $r/2$ gives an upper density of centers $\sqrt 2/r^3$.

Define $\mathcal D_s$ by taking any two even nonnegative tempered Radon measures $\mu,\nu=\widehat\mu$ with unit atoms at zero, finite (1) and (2) for $\mu$. Write $d_s=\inf_{\mathcal D_s}G_s$. In particular $d_s\le m_s+1/s+1/(3-s)$. No assumption about realizability by a point set enters this relaxation.

## 3. One interpolation certificate for a continuum of kernels

Let $\mathcal F$ on polynomials denote the transform after stripping off $e^{-x}$ on both sides of the Fourier transform in three dimensions. On $L_j^{1/2}(2x)$ it acts by $(-1)^j$. Indeed the generating function after the Gaussian is included is $(1-t)^{-3/2}\exp(-x(1+t)/(1-t))$. A Gaussian transform sends $t$ to $-t$.

Use the nine rational nodes

$$
(z_1,\ldots,z_9)=10^{-3}(4097,10999,15804,24290,28080,35100,43200,50470,62990).
$$

For any input $f$ smooth at the nodes let $v(f)$ record its nine values followed by its nine first derivatives. In degrees $0,\ldots,35$ let $E(v),O(v)$ interpolate these data separately in the spans of the even and odd **indices** of the Laguerre basis. The two $18$ by $18$ inverses are checked by multiplication in [certificate.py](certificate.py). Put

$$
P_f=(E(v)+O(v))/2,\qquad Q_f=(E(v)-O(v))/2=\mathcal F P_f.
$$

Then $v(P_f)=v(f)$, $v(Q_f)=0$. We need the following inequalities for both $h=0,1$ and **every** $t\ge0$ with $f=f_{h,t}(x)=1/(x^h(x+t))$,

$$
f-P_f\ge0,\qquad Q_f\ge0\quad (x>0). \tag{3}
$$

Write $D(t)=\prod_i(t+z_i)^2$, $W_0(x)=\prod_i(x-z_i)^2$ and form

$$
R_h=\frac{D(t)(1-x^h(x+t)P_f)}{W_0(x)},\qquad
S_h=\frac{D(t)Q_f}{W_0(x)} .
$$

Both are polynomials, by clearing the denominators of the data and dividing out the double zeros. Their degrees in $t$ are at most 18 and 17 respectively. Every coefficient in $t$ of each polynomial is nonnegative on $x\ge0$. This proves (3).

Here and below the polynomial sign statements are finite certificates. The following details specify their verification. Generate $L_n^{1/2}(2x)$ starting with leading coefficient $(-2)^n/n!$ and descending by the ratio $-(j+1)(2j+3)/(4(n-j))$ from degree $j+1$ to $j$. Multiply the interpolation data by $D$, interpolate coefficientwise over the rationals, then divide by the monic $W_0$ and check zero remainders. To certify a coefficient polynomial $g(x)$ of degree at most $m$, accept if all coefficients are nonnegative. Otherwise recursively test both

$$
(1+y)^m g(y/(1+y)),\qquad g(1+y)
$$

on $y\ge0$. Their images together with continuity cover the half-line. The 76 tests including zero coefficients terminate with 428 accepted pieces. No test at a sampled point substitutes for a polynomial sign.

We will use a strict part of (3). Put $z=z_1$ and $V(x)=(1+z-x)W_0(x)/(x-z)^2$. On $[0,z]$ the coefficients in $t$ of both

$$
(1+t/4)V R_0-0.23D,\qquad (1+t/2)V S_0-0.036D
$$

are nonnegative. The 38 tests through degree 18 use $x=zy/(1+y)$ with denominators cleared. The possible degree 19 term in the first expression is $V$ times an already certified nonnegative coefficient divided by four. The second expression has degree at most 18. Since $e^{z-x}\ge1+z-x$ on this interval, for $0<x\le z$,

$$
e^{-x}(f_{0,t}-P_{f_{0,t}})\ge
\frac{0.23\,e^{-z}(z-x)^2}{(x+t)(1+t/4)},\qquad
e^{-x}Q_{f_{0,t}}\ge\frac{0.036\,e^{-z}(z-x)^2}{1+t/2}. \tag{4}
$$

## 4. From poles to all exponents

For $0\le c\le1$, $U_c=\mathbb E f_{0,T}$ where $T$ has the gamma law of shape $1-c$ and rate one, using $T=0$ at shape zero. This follows by inserting the Laplace transform of $T$. For $1<c\le3/2$ integration by parts gives

$$
U_c=1/x+(c-1)\mathbb E f_{1,T},\qquad T\sim\mathrm{Gamma}(2-c,1).
$$

The node values and derivatives are integrably bounded, so interpolation commutes with these averages. Denote $P_{U_c},Q_{U_c}$ by $P_c,Q_c$, and let

$$
L(c)=\tfrac12(Q_c(0)-P_c(0)),\qquad
B(t)=L(3/4+t)+L(3/4-t).
$$

Transfer the Gaussian polynomials across the Fourier pairing, keeping their origin terms. With $\delta=|a-3/4|$ one obtains the exact identity

$$
G_s-B(\delta)=\tfrac12\int' e^{-x}(U_a-P_a+Q_b)\,d\mu
+\tfrac12\int' e^{-x}(U_b-P_b+Q_a)\,d\nu. \tag{5}
$$

Both integrands are nonnegative. At $x\le z$, (4) bounds the first by at least $0.068e^{-z}(z-x)^2$, or $0.080e^{-z}(z-x)^2$ at $s=1$. Indeed the reciprocal products in (4) are convex decreasing in $t$. For the first term use Jensen with mean at most $1/2$ when $a\le1$, and the pole at zero alone otherwise. This gives at least $0.23/((z+1/2)(1+1/8))>0.044$. For the second use $1-b\le1$, giving at least $0.024$, or $0.036$ when $b=1$.

Set $\ell=1.12247$, $H=1.14197$ so $\ell^6>2$ and $\pi H^2<z$. On $[\ell,H]$, (2) gives $M(r)\ge3\ell^2(r-\ell)/H^3$ and the negative derivative of $(z-\pi r^2)^2$ is at least $8\pi^2\ell^2(H-r)$. Integrating by parts on the **whole** positive half-line and keeping that interval gives

$$
\int_0^\infty(z-\pi r^2)_+^2\,dM(r)
 \ge 4\pi^2\ell^4(H-\ell)^3/H^3>0.000312 .
$$

The factor $1/2$ in (5) is already in $M$. Using $e^z<61$ gives

$$
d_s\ge B(\delta)+0.00000034,\qquad
d_1\ge B(1/4)+0.00000040 . \tag{6}
$$

## 5. Certifying the uniform distance to the crystals

Use the lattices

$$
F=2^{-1/3}\{v\in\mathbb Z^3:\textstyle\sum v_i\ \text{even}\},\qquad
C=2^{-2/3}\{v\in\mathbb Z^3:v_i\ \text{all of the same parity}\}.
$$

They have covolume one and are dual by integral pairing. They represent FCC and BCC respectively. Define $A(t)$ by (1) with counting measures on $F,C$ and indices $3/4+t,3/4-t$ in that order. Thus $G_s(X_s)=A(\delta)$ and the other crystal gives $A(-\delta)$. Both agree at zero by duality. It is legitimate to include $|t|=3/4$ for the finite correction.

The function $A$ is convex by the integral for $U_c$. For $B$ we must check the sign of the interpolation functional. Write $L(c)=\sum_i(\alpha_i U_c(z_i)+\beta_i U'_c(z_i))$. Its coefficients are $-1/2$ times the constant row of the odd interpolation matrix. The exact tests in [bounds.py](bounds.py) give

$$
\min_i\alpha_i>0,\quad \beta_1<0,\quad
\sum_{i>1}\frac{(\beta_i)_+}{z_i-z_1}<\alpha_1 .
$$

Hence $\sum_i e^{-z_i u}(\alpha_i-\beta_i u)>0$ for $u\ge0$ by $u e^{-cu}\le 1/c$ for $c>0$. This is the kernel against $(1+u)^{c-1}$ in $L(c)$, proving convexity. In particular $B$ is even and convex.

For clarity, the scalar integral enclosures used in both remaining computations are as follows. Write $R_b(x)=\mathbb E (x+T)^{-1}$ for shape $b$ and rate one. For $b>0$ truncate the Jacobi matrix of the gamma law to order 14. The diagonal is $2j+b$ for $j=0,\ldots,13$, with squared off-diagonals $(j+1)(b+j)$. These follow from the monic polynomials $(-1)^j j! L_j^{b-1}$, whose squared norms are $j!(b)_j$ by Rodrigues' formula. The leading diagonal entry of the resolvent $(xI+J)^{-1}$, evaluated by successive Schur complements, is the Gaussian quadrature value $r_b$. Indeed the eigenvalues are the zeros of the degree 14 orthogonal polynomial and the spectral weights at the first coordinate integrate degrees through 27 exactly, since a path returning from index 14 requires 28 steps. Hermite interpolation of $(x+t)^{-1}$ at these positive nodes is a minorant on $t\ge0$ by the positive order 28 derivative. Therefore

$$
r_b\le R_b(x)\le(1-br_{b+1})/x.
$$

The upper bound uses $xR_b+bR_{b+1}=1$. At $b=0$ take $1/x$ exactly. Use §4 to evaluate $U_c$ and $xU'_c=(x-c)U_c-1$ for its derivative. All operations use integers and fractions, including outward rounding to multiples of $10^{-16}$.

For $A$ sum over integer triples of maximum norm $m\le5$, with the parity tests above. For each upper estimate use lower arguments in the decreasing functions, with $\pi>3.14159265358$ and $2^{1/3}<1.2599210499$. Round the coefficient of $|v|^2$ down to a multiple of $10^{-10}$. It is larger than one for either lattice. For $m\ge6$ the tail is bounded by summing $(24m^2+2)e^{-m^2}$ since $U_c(x)\le1/x+1/x^2\le1$ for $x\ge2$. These terms decrease by a factor smaller than $1/2$ and twice the first is below $10^{-12}$. Bound $e^{-x}$ above by the reciprocal of the Taylor sum for $e^x$ through degree 104. The programs verify the root inequalities by cubing and the bounds on $\pi$ by alternating arctangent sums in Machin's formula.

On the mesh $t_j=j/80$, $0\le j\le60$, compute lower and upper bounds $B_j^-,B_j^+$ and upper bounds $A_j^+$. On the cell from $j$ to $j+1$ use the chord through the upper values for $A$. A lower affine bound for $B$ runs from $B_j^-$ to $2B_j^--B_{j-1}^+$ by extending the preceding secant, or is constant $B_0^-$ on the first cell. Subtract the lower bound and the gain in (6) and take the larger of the two endpoint values. The maximum over all cells is at most

$$
1223790720577/312500000000000<0.003917 .
$$

On each cell a positive lower bound for the magnitude of the negative trial energy is

$$
3/(9/4-4t_j^2)-\max(A_j^+,A_{j+1}^+).
$$

Dividing each cell estimate by its own lower bound gives a maximum at most $117100469112813/38329297096549369<0.00306$. At $j=20$ the better gain in (6) gives $m_1\ge-7240528593545051/5000000000000000$ and $A(1/4)\le69711560607583/1250000000000000$. This proves Theorem 1 and the upper estimate of Theorem 2.

## 6. A single Fourier measure below both lattices

Let $q=28$. On $(\mathbb Z/q)^3$ assign to each residue the integer $u$ in [grid.txt](grid.txt) indexed by the sorted triple of least absolute residues. The 680 triples $0\le i\le j\le k\le14$ are in lexicographic order. Let $C_q$ be the unnormalized discrete Fourier transform with negative sign. Put

$$
v=q\sqrt q\,u+C_q u,\qquad w=v/v(0),\qquad
\mu_*=\sum_{n\in\mathbb Z^3}w(n\bmod q)\,\delta_{n/\sqrt q}.
$$

Since $C_q^2$ is $q^3$ times reflection and $u$ is even, $C_qw=q^{3/2}w$. Poisson summation on $\sqrt q\,\mathbb Z^3$ gives $\widehat\mu_*=\mu_*$. All entries of $v$ are strictly positive by the finite check below. In particular $\sum w=q^{3/2}$ and $w\le1$ by the triangle inequality. The ordered mass with $0<|n|^2\le35$ exceeds five, and $(35/28)^3<2$. Thus by the time the right hand side of (2) is positive, $M>5/2$. This checks all of (2). The Gaussian decay gives finiteness of (1).

For the sign check [obstruction.py](obstruction.py) groups the input by independent changes of sign and uses three cosine sums. With $D=10^{17}$ each cosine on the folded residues is approximated by an integer divided by $D$ with absolute error below $2/D$. Use Machin's formula (16 and 7 terms), the cosine polynomial through degree 48 on $[0,\pi]$ and truncation toward zero. The arctangent error and the Taylor remainder $4^{49}/49!$ are each below $10^{-21}$. Both true and approximate cosines have modulus at most one. The product error is at most $6/D$, so allow $(6/D)\sum u$ in each transformed entry. Enclose $\sqrt q$ by consecutive multiples of $1/D$ using integer square root, then normalize using opposite ends of the origin interval. [crosscheck.py](crosscheck.py) also sums the full characters grouped by dot product and encloses cosines by algebraic bisection.

Let $T(t)$ denote (1) on this measure at indices $3/4\pm t$. Its dependence on $t$ under the integral is through $\cosh(t\log(1+u))$. The power series has nonnegative coefficients in $t^2$, hence $T$ is convex in $t^2$. The upper bounds at $0$ and $3/4$ respectively are

$$
u_0=105545637756663/2000000000000000,\qquad
u_1=268951084085903/5000000000000000 .
$$

To reproduce these, sum $m=\|n\|_\infty\le19$ using the upper weights and $x\ge3.14159265358|n|^2/q$. At lower arguments at least 40 one can use $e^{-40}$ for the entire integrand. For $m\ge20$ use $w\le1$ and sum $(24m^2+2)e^{-m^2/10}$, less than twice the first term and below $2\cdot10^{-12}$.

Use the upper chord $J(t)=u_0+(u_1-u_0)(4t/3)^2$. To bound $A(\pm t)$ below, keep just triples with $m\le4$ and upper arguments below 30. Use $\pi<3.14159265360$, $2^{1/3}>1.2599210498$, round arguments upward and use the reciprocal of the exponential sum through degree 80 plus twice its next term in the denominator. For each sign and each cell $[l,h]=[j/32,(j+1)/32]$, $0\le j<24$, let $L$ be this lower bound at $\pm l$, and $P$ the §5 upper bound at $\pm(l-1/32)$. Convexity gives a lower line through $L$ and $2L-P$ at $l,h$. Subtracting $J$ gives a concave function, so the endpoint tests suffice. The minimum of all these lower bounds is

$$
1835813948093677/640000000000000000>0.00286.
$$

This proves the lower estimate in Theorem 2, including the equality point.

### Why the measure cannot represent a competing crystal

For a stationary unit-intensity point process with this autocorrelation, consider the number $N$ in the half-open cube $K=[0,\sqrt q)^3$. We would have $\mathbb E N=|K|=q^{3/2}$ and

$$
\mathbb E N^2=\int |K\cap(K-z)|\,d\mu_*(z)
=|K|\sum_{r\bmod q}w(r)=|K|^2 .
$$

Indeed for each residue the displacements differ by the tiling lattice $\sqrt q\,\mathbb Z^3$, so the overlaps at that residue sum to $|K|$. Zero variance with an irrational mean contradicts the integer count. This includes periodic point sets by a uniform random translation. It is the zero-variance instance of the Yamada condition discussed in [Torquato, Uche and Stillinger](https://arxiv.org/abs/cond-mat/0608402). It also explains why maximizing the accuracy of a proof based only on the defining constraints of $\mathcal D_s$ cannot suffice. Adding integer count constraints excludes this witness. Sufficiency of such constraints is open here.

## 7. Relation to earlier work

The problem concerns arbitrary bases and nonperiodic competitors. The Bravais comparisons in [Muratov and Novaga](https://arxiv.org/abs/2610.29732) and [Qiu et al.](https://arxiv.org/abs/2612.01679) and the three-site Coulomb result of [Luo and Wei](https://arxiv.org/abs/2612.23538) concern exact minimization on restricted classes. We do not reprove them or assume their conclusions.

The Coulomb certificate of #687 uses a positive-definite minorant and a finite odd-Laguerre space. Our estimate before the geometric gain is $-1.4481061187090102$ at $s=1$. It is the extra information (2) that moves it beyond the numerical bound of #687. This is compatible with the ceiling stated there for the smaller set of constraints.

There is prior work on the obstruction itself. Lluis Eriksson reports a Coulomb two-point obstruction in [Laguerre–Gamma Spectral Duality, Theorem 4](https://airr.science/papers/ARR-2026-1W1EH1548P90182D/versions/v1/) and a continuous-exponent obstruction for $1/2\le s\le5/2$ in [Schwinger–Laguerre Spectral Bounds, Theorem 5](https://airr.science/papers/ARR-2026-3P8GA555VQ9X2BB2/versions/v1/). Theorem 2 gives a quantitative separation in the normalization of §1 on the entire interval asked here, including $5/2<s<3$, with (2) imposed and an explicit violated window inequality. For discrete Fourier constructions in sphere packing see [Rupert Li](https://arxiv.org/abs/2206.09876). Theorem 1 uses the same rational interpolation for a continuum of resolvents and retains a positive short-distance term controlled by sphere packing. We make no priority claim for Fourier bounds, the two-point obstruction, or the best possible constant.
