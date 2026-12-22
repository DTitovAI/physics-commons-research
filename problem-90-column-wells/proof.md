# A column criterion for the three-dimensional first moment, with a sharp-coefficient range for bent wells

Write $W=V_-\in L^{5/2}(\mathbb R^3)$ for the nonnegative depth. By form comparison it suffices to use $-W$. Write $x\in\mathbb R^2$ for two coordinates and $z\in\mathbb R$ for the third. The direction of $z$ can be chosen freely once for the whole argument. All traces count multiplicity and $T_-$ denotes the positive negative part.

## 1. Results

Here are two sufficient conditions for

$$
 \operatorname{Tr}(-\Delta-W)_-\le \frac{1}{15\pi^2}\int W^{5/2}. \tag{1}
$$

These are restricted families. In fact a strict improvement of the right side is available in the examples below.

* In almost every column, allow a finite or countable collection of disjoint wells. Well $i$ has a core of length $2a_i/\sqrt{M_i}$ and depth at most $M_i>0$. There is empty space at least $3/\sqrt{M_i}$ long on **each** side, with the enlarged intervals pairwise disjoint up to endpoints. Outside the cores the depth vanishes. Centers, lengths and depths can depend measurably on $x$. If the cores are filled at depth $M_i$, then $a_i\le5/2$ suffices. For a single core per column without any other wells, $a\le27/10$ suffices. See §4 for a test allowing both variable filling and compensation between columns.
* For a flat well of constant depth $M$, take any measurable horizontal set $D$ of finite positive area. In each column over $D$, put a single interval at an arbitrary measurable center $c(x)$ with half-length $a(x)/\sqrt M$. Suppose the area-normalized distribution of $a(x)$ has density $2a/A^2$ on $0<a<A$. Then **$A\le4$ suffices**. This includes ellipsoids with scaled half-length at most 4 along the chosen principal direction, with no constraint on the other two semiaxes. It includes arbitrary vertical translations depending on $x$. Multiple such families can coexist with $A_i\le15/4$ if the separate collars above are available wherever they overlap horizontally. The depths $M_i$ can differ between families.

For an ellipsoid use normalized polar radius $\rho$ on its projected ellipse. Then $a=A\sqrt{1-\rho^2}$ and normalized area has radial density $2\rho$. No change of the kinetic energy under a bending map is assumed.

## 2. Where the coefficient comes from

Let $h_x=-\partial_z^2-W(x,\cdot)$ on the line, with negative eigenvalues $-\kappa_j(x)^2$. Define

$$
 B(x)=\int W(x,z)^{5/2}\,dz,\qquad C(x)=\operatorname{Tr}(h_x)_-^2=\sum_j\kappa_j(x)^4 .
$$

The sharp one-dimensional moment-two inequality gives $C\le 8 B/(15\pi)$. The following lift keeps $C$ itself. Put

$$
 K=\frac{2}{\sqrt3}\frac{1}{8\pi},\qquad c_*=\frac{4\sqrt3}{15\pi}.
$$

Then

$$
 \operatorname{Tr}(-\Delta-W)_-\le K\int C(x)\,dx
 =\frac{\int B}{15\pi^2}- K\int(c_* B-C). \tag{2}
$$

Indeed discard the positive part of $h_x$, then use the two-dimensional **operator-valued** first-moment bound on the potential $-(h_x)_-$ in the other two variables. To spell out that step, with $x=(u,v)$ and nonnegative $F(x)$ compress first to a finite-dimensional vertical space. At each $u$ let $G(u)=(-\partial_v^2-F(u,\cdot))_-$. Discard the positive part once more. The one-dimensional operator-valued first-moment estimate of [Read–Schulz, (2.1)](https://arxiv.org/html/2609.10478v2) bounds the trace by

$$
 \frac{2}{\sqrt3}L_{1,1}^{\rm cl}\int \operatorname{Tr}G(u)^{3/2}\,du.
$$

The one-dimensional operator-valued moment $3/2$ inequality of [Laptev–Weidl, Theorems 2.1 and 2.2](https://arxiv.org/abs/math-ph/9903007) bounds the integral by $L_{3/2,1}^{\rm cl}\int \operatorname{Tr} F^2$. Here $L_{1,1}^{\rm cl}=2/(3\pi)$, $L_{3/2,1}^{\rm cl}=3/16$. The scalar moment-two inequality above follows from the same higher-moment theorem.

For completeness, the fiber operators form a measurable family by truncating $W$ first and passing to the form limit. Almost every slice belongs to $L^{5/2}$. The finite-compression estimates apply by the trace variational principle to any finite orthonormal test family of smooth finite sums of tensor products, taking the vertical space to contain their vertical factors. Compression cannot increase the squared Hilbert–Schmidt norm of $F$. Smooth tensor sums are a form core, since $W\in L^{5/2}$ is infinitesimally form bounded by Sobolev interpolation, and finite families can be reorthonormalized in the approximation. This proves (2) without differentiating any eigenvectors or column centers.

In particular any measurable envelope $C\le E$ gives (1) if $\int E\le c_*\int B$, with the remainder in (2) using $E$ instead of $C$. It is enough to have the correct sign in the integral.

## 3. A computable envelope with empty collars

Cut a column at the outside ends of the collars, allowing Neumann boundary conditions. Bound the core by a square well of depth $M$. Discard only the remaining free pieces, which contribute no negative spectrum. This comparison also holds for countably many pieces. Indeed the original form dominates the direct sum of the cell forms evaluated on the restrictions, with a zero form on the leftover set. One can first retain finitely many wells and use monotone form convergence. The cell bound therefore sums by min–max.

Scale lengths by $\sqrt M$, energies by $M$. The reference core is $(-a,a)$ at depth one. Use $b=3$ for the scaled collars or $b=\infty$ for a single well on the whole line. A negative eigenvalue is $-p^2$, $0<p<1$. Put $h=\sqrt{1-p^2}$ and

$$
 w=p\tanh(bp)\quad (b<\infty),\qquad w=p\quad (b=\infty).
$$

Indeed on the right collar the wave is a multiple of $\cosh(p(a+b-z))$, or the decaying exponential in the infinite case. At the core boundary its outward derivative divided by its value is $-w$. Matching the even cosine and odd sine gives exactly

$$
 a h= j\pi/2+\arctan(w/h),\qquad j=0,1,\ldots,\quad j\pi/2<a. \tag{3}
$$

The left side decreases and the right side increases strictly with $p$, so each listed branch has one root. The threshold zero is excluded. Each $p_j(a,b)$, extended by zero before the branch enters, is nondecreasing in $a$. Define

$$
 R_b(a)=\frac{\sum_j p_j(a,b)^4}{2a}.
$$

The envelope is $E=\sum_i 2a_i M_i^2 R_{b_i}(a_i)$, because the physical eigenvalues scale by $M_i$. The line value at $b=\infty$ uses the whole column and cannot be applied to interacting wells separately.

## 4. Quantitative bounds and filling

The following uniform upper bounds are certified in §5.

| $b$ | $a$ up to | upper bound $s$ on $R_b$ |
|---|---:|---:|
| 3 | 1/2 | 0.0500 |
| 3 | 1 | 0.1100 |
| 3 | 3/2 | 0.1350 |
| 3 | 2 | 0.1410 |
| 3 | 9/4 | 0.1440 |
| 3 | 5/2 | 0.1465 |
| $\infty$ | 27/10 | 0.1469 |

For each cell write $f_i=\int_{\rm core}W^{5/2}\,dz/(2a_iM_i^2)$. A sufficient test is

$$
 \int\sum_i 2a_iM_i^2(s_i-c_* f_i)\,dx\le0 . \tag{4}
$$

Use finite total envelope for this formula. One can use the actual one-dimensional ratio or its certified upper bound for $s_i$. For $a_i\le1$ and $b_i=3$, filling $f_i\ge3/4$ suffices even with an irregular profile. For filled cells $f_i=1$ and every tabulated entry is strictly below $0.147<c_*$.

For the second family in §1, the ratio of the integrated envelope to the filled cost is

$$
 \overline R_b(A)=\frac{3}{A^3}\int_0^A a^2 R_b(a)\,da .
$$

The same verification proves $\overline R_3(A)\le0.14699$ through $A=15/4$ and $\overline R_\infty(A)\le0.14699$ through $A=4$, uniformly starting at zero. Summation over families proves the claim. This genuinely uses averaging. At $a=3$ the line alone has $R_\infty(3)>c_*$.

## 5. Reproducible rational certificate

The accompanying [verify.py](verify.py) uses only standard Python. Floating point proposes rational upper brackets. The complete acceptance tests use integer and rational arithmetic. The following details give the mathematical reduction to the finite tests.

1. For $0<a\le1/256$ only the first root occurs. Concavity of $\tanh$ on the positive half-line gives $w\ge p^2/2$ for either collar. As $w=h\tan(ah)\le 2a$, one has $R_b(a)\le8a$.
2. On an interval $[l,r]$ with $l>0$, upper-bound $R_b$ by $\sum p_j(r,b)^4/(2l)$. There are at most three branches through $a=4$, and at most two through $a=3$. Allowing a small positive upper bracket for an absent root is harmless.
3. To check the brackets let $C=\cos(ah)$, $S=\sin(ah)/h$, $D=w C-h^2 S$ and $G=w S+C$. Put $\theta=\arctan(w/h)$. Then $D$ has the sign of $\sin(\theta-ah)$ and $G$ the sign of $\cos(ah-\theta)$. For branch zero require $C>0,\ D\ge0$. For branch one require $S>0,\ G\ge0$. For branch two require $ah\le3$ or $C<0,\ D\le0$. In the last case $-\pi/2<ah-\theta\le4<3\pi/2$ and $C<0$ forces $ah-\theta>0$. These checks imply $ah\le j\pi/2+\theta$ in each case, hence bound the root from above.
4. Compute $C,S$ by alternating Taylor sums in $a^2(1-p^2)$ through terms with indices 11 and 12 starting at zero. The tails decrease there even at $ah=9/2$. A lower bound for $w$ at $b=3$ follows by replacing $\exp(6p)$ by its positive Taylor sum through degree 28 in $p(\exp(6p)-1)/(\exp(6p)+1)$. The signs required in step 3 make this lower bound sufficient for every test.
5. The pointwise table subdivides each band until the test in step 2 succeeds on every piece. For the averaged table use cells of length $1/256$, applying the upper bound on each piece with weight $r^3-l^3$. The upper bound for the accumulated numerator $3\int_0^A a^2 R_b(a)\,da$ minus $0.14699 A^3$ is affine in $A^3$ within every cell. The endpoint checks therefore suffice for the whole continuum. The initial bound in step 1 applies throughout the first cell.
6. As a reverse test at $a=3,b=\infty$, the script verifies $D<0,C>0$ at $p=23/25$ and $G<0$ at $p=16/25$. These give strict lower bounds on the first two roots by the same angle comparison. Their fourth powers already sum to more than $6c_*$. The comparisons use $333/106<\pi<355/113$.

7. For a ball at $A=9/2$ take cells of width $1/128$ starting at zero. At the left endpoint $l$, lower-bracket the three possible roots, using zero whenever a proposed point is nonpositive. For positive proposals require, respectively, $C>0,D<0$, or $G<0$, or $C<0,D>0$. Because $ah\le9/2<3\pi/2$, these force $ah-\theta>0,\pi/2,\pi$ respectively. The lower sum uses the monotone numerator and the exact weight $3(r^2-l^2)/4$ for the interval $[l,r]$, followed by division by $A^3$. Omitting the first tiny cell only lowers the sum. This gives $\overline R_\infty(9/2)>0.148>c_*$. For a ball every slicing direction has this same obstruction. The sufficient range through 4 is not claimed maximal.

The obstruction concerns the intermediate upper bound in (2). It does not disprove (1). General wide columns need an additional estimate. This is a partial analytic result with a finite rational component, without a universal Lean proof or a violating Ritz certificate.
