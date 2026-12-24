# 3. The winding observable at finite and infinite time

Use the cylinder of [part 1](1-seam.md) with spatial length $L=2s\ge6$ and periodic time of length $M\ge s$. Write $H_y$ for a straight winding in $x$ at row $y$ at a given time. Use the unnormalized trace and set
$$
 f=(L+1)^{-1}\sum_{y=0}^L\operatorname{Tr}H_y,\qquad
 A=\mathbb E |f|^2,\qquad C_h=\mathbb E\,\overline{f(0)}f(h).
$$
The center symmetry makes the mean zero. Also $|f|\le N$. We first take $L\le b$. All constants may depend on $N$.

## Norm without a smooth change of variables

For every row, including the boundary,
$$
 \mathbb E|\operatorname{Tr}H_y|^2\ge1. \tag{8}
$$
Use $x$ for transfer. After temporal gauge in that direction, $H_y$ is a single residual seam rotation at a vertex of the transverse lattice, up to inversion and conjugation. The absolute trace squared is $1+\chi_{\rm adj}$, since conjugation on matrices splits into scalar and traceless parts, the latter irreducible for $SU(N)$. In the raw transfer trace $\operatorname{Tr}(R_x^L U_g)$, integrate the residual vertex rotations $g$ against product Haar measure. The trivial term gives the partition function. For the adjoint term the integral of $U_g$ is the gauge representation's adjoint isotypic projection at that vertex times the trivial projections elsewhere, divided by $N^2-1$. This follows from character orthogonality, with the adjoint character real. The projections commute with one another. The resulting trace against $R_x^L$ is nonnegative, proving (8). The transfer in this argument has not already been projected to the physical subspace.

To compare two rows, conjugate one winding by a connecting $y$ segment. Split both windings at $L/2$ and insert the corresponding connector at that point. Telescoping unitary products bounds the distance by a sum of two half-circle rectangular errors, with $y$ length $d=|y-y'|$. For $d>0$, both periods are at least $d/2$. Apply (1) of [part 2](2-rectangles.md) with $n=L/2$, then $|\operatorname{Tr}H|^2\le N\|H\|_F^2$ on differences. For $d=0$ the error vanishes. Thus
$$
 \mathbb E|\operatorname{Tr}H_y-\operatorname{Tr}H_{y'}|^2
 \le C L\log(2+L)/b .
$$
Subtracting half the mean pairwise squared difference from the mean row square gives
$$
 A\ge 1-C L\log(2+L)/b. \tag{9}
$$

Use time for transfer again. The straight paths in the average have disjoint edges, so their sum of squared edge frequencies is $L/(L+1)$. The one-step estimate (3) and concavity yield
$$
 0\le A-C_h\le C h/b,\qquad 0\le h<M . \tag{10}
$$
The correlator is real by the transfer expansion. These estimates are uniform in $M\ge s$.

## The finite trace, with no spectral counting assumption

Now take $M=s$, $h=\lfloor s/2\rfloor$ and $\tau=h/s\in[1/3,1/2]$. Choose the sign convention in which multiplication by $f$ increments center charge by one, modulo $N$. Set
$$
 X_q=\frac{\operatorname{Tr}(P_q T^s |f|^2)}{Z_P(s)},\qquad
 \sum_q X_q=A,\qquad 0\le X_q\le N^2\theta_q.
$$
In the expansion of $C_h$ the contribution starting in $q$ is
$$
 \frac1{Z_P(s)}\sum_{i\in q,\ j\in q+1}
 (\lambda_i^s)^{1-\tau}(\lambda_j^s)^\tau
 |\langle j,fi\rangle|^2
 \ \le\ X_q^{1-\tau}X_{q+1}^\tau.
$$
Hölder gives the inequality. The two endpoint sums are obtained by completeness in the physical space, since $f$ is gauge invariant and $f^*f=ff^*=|f|^2$ as multiplication operators. In particular the second endpoint sum is $X_{q+1}$ even for complex $f$.

For $0\le\tau\le1/2$, weighted arithmetic-geometric mean on $x,\sqrt{xy}$ with weights $1-2\tau,2\tau$ gives
$$
 (1-\tau)x+\tau y-x^{1-\tau}y^\tau
 \ge \tau(\sqrt x-\sqrt y)^2 .
$$
Summing cyclically and using (10) shows that $\sum_q(\sqrt{X_q}-\sqrt{X_{q+1}})^2\le C s/b$. Since $X_q\le N^2$, all $X_q$ differ from their mean $A/N$ by at most $C\sqrt{s/b}$. Consequently
$$
 \theta_{\ne0}\ge\frac{(N-1)A}{N^3}-C\sqrt{s/b}
 \ge\frac{N-1}{N^3}
 -C\left(\frac{L\log(2+L)}b+\sqrt{\frac Lb}\right). \tag{11}
$$
It is the **weighted** masses $X_q$ that approximately agree. We do not assert equipartition of the actual trace.

For $N=2,3$ the leading constants $1/8,2/27$ both exceed $1/26$. Choosing $c>0$ sufficiently small and $b$ sufficiently large, whenever $3\le s\le cb/\log(2+b)$ the last cut in part 1 by itself contributes more than $1/26$ to $\delta$. Therefore the mixed-boundary sufficient test with tolerance at most $1/25$ fails. This locates a lower bound on the required size, without asserting success at any larger size.

## Infinite time with fixed transverse section

At fixed $b,L$ let $M\to\infty$ first. The normalized trace converges for each fixed lag to the vacuum expression since the physical transfer is trace class with simple largest eigenvalue $\lambda_0$ and normalized positive eigenvector $\Omega$. In particular $C_h\to\langle f\Omega,(T/\lambda_0)^h f\Omega\rangle$. Denote this limit by $C_h^\infty$. Choose $c'>0$ small and $b$ large. For even $6\le L\le c'b/\log(2+b)$, (9) gives $C_0^\infty\ge1/2$. The normalized spectral measure in $f\Omega$ is supported in the fundamental winding sector, has support in $[0,1]$ in eigenvalue ratio, and has first moment at least $1-C/b$ by (10). Thus for its sector's top eigenvalue ratio and all integers $h\ge1$,
$$
 r_{\rm w}\ge1-C/b,\qquad
 C_h^\infty\ge(1-C' L\log(2+L)/b)(1-C/b)^h . \tag{12}
$$
The second assertion is Jensen's inequality. These are lower bounds on a charged correlation in a finite spatial cylinder. The local plaquette has zero center charge. Neither this mode nor (11) refutes exponential clustering of that plaquette.
