# A density-only criterion for binding inverse Kohn–Sham potentials on the line

Denis Titov · Independent researcher · 6 December 2026
Proposed solution to [PC-3712](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3712). AI assistance and provenance are described in the [work log](log.md).

## 1. Statement

Use kinetic energy $-d^2/dx^2$. Let $\rho\ge0$, $\int_{\mathbb R}\rho=1$ and $\sqrt\rho\in H^1(\mathbb R)$. Use the continuous representatives. Fix any finite $N\ge 1$. The following are equivalent.

* There is a real distribution $v$ with
  $|\langle v,|f|^2\rangle|\le\varepsilon\|f'\|_2^2+C_\varepsilon\|f\|_2^2$
  for all test functions and every $\varepsilon>0$, such that $h=-d^2/dx^2+v$ has its first $N$ levels strictly below its essential spectrum and the ground-state density of $N$ noninteracting spinless fermions is $N\rho$.
* All three of the following tests hold.

**P.** $\rho(x)>0$ at every finite point.

**L.** For $b=(\log\sqrt\rho)'$, defined locally in the weak sense by P,

$$
\sup_{a\in\mathbb R}\int_a^{a+1}|b|^2<\infty.
$$

**T.** There exist finite $C,R>0$ such that

$$
\int_x^\infty\rho(t)\,dt\le C\rho(x)\quad(x\ge R),\qquad
\int_{-\infty}^x\rho(t)\,dt\le C\rho(x)\quad(x\le-R).
$$

These tests use the prescribed density alone. The same **normalized** profiles work for every finite particle number, with the potential allowed to depend on $N$. Allowing ground-state mixtures makes no difference. For the potential constructed below we set the highest occupied level to zero and obtain $\inf\sigma_{\rm ess}(h)\ge 1/(4C^2)$ for each admissible tail constant $C$.

The starting point on bounded intervals is [Corso, Theorem 2.3 and Remark 2.1](https://arxiv.org/pdf/2504.05501). The passage to the full line, the two uniform tests and their converse are the subject of this note. The hypotheses on the potential matter. For instance a confining quadratic potential lies outside this form class.

## 2. One-dimensional preliminaries

A potential as in the statement defines a continuous bilinear form on real $H^1$ by polarization and extension. Its restriction as a distribution to a bounded open interval belongs locally to $H^{-1}$. Indeed, pair a compactly supported test function with a smooth cutoff equal to one on its support in the polarized form, using the same cutoff on a fixed compact subinterval. Locally write $v=Q'$ with $Q\in L^2_{\rm loc}$, by representing an $H^{-1}$ functional as an $L^2$ function plus a derivative and integrating the first term. Products with $H^1_{\rm loc}$ functions are understood by duality on compact sets.

For a real weak eigenfunction $y$ at energy $a$, set $z=y'-Qy$. Then

$$
y'=Qy+z,\qquad z'=-(a+Q^2)y-Qz .
$$

Both components have locally absolutely continuous representatives. The integrable coefficients give uniqueness of initial data by the integral equation. At a zero $x_0$ of $y$, the integrating factor for the first equation gives $y(x)=z(x_0)(x-x_0)+o(|x-x_0|)$. A nonzero solution therefore changes sign at any zero. The lowest eigenfunction, when it exists, is strictly positive up to sign since taking an absolute value preserves the minimizing form and norm.

Write $W_{ij}=y_i'y_j-y_i y_j'$. Cancelling the common $Q$ gives a continuous Wronskian with

$$
 W_{ij}'=(a_j-a_i)y_i y_j . \tag{1}
$$

On the line, for $H^1$ eigenfunctions, $W_{ij}$ and its derivative are integrable, so it tends to zero at both ends. In particular two eigenfunctions with the same energy are proportional by uniqueness. The same simplicity holds on a finite interval for a potential in $(H^1)^*$ and the full $H^1$ form domain. Indeed testing the two weak equations against $\chi y_j,\chi y_i$ and subtracting gives $\int W_{ij}\chi'=(a_i-a_j)\int\chi y_i y_j$ for every smooth $\chi$ up to both endpoints. At equal energies a constant Wronskian must therefore vanish. This argument also covers endpoint terms. Consequently the many-body ground density for a filled set of lowest levels is the sum of the squares of real orthonormal orbitals, and the corresponding Slater determinant is unique up to phase.

Here are two more facts used below.

1. Suppose that $y$ is a real eigenfunction with no zeros on a half-line. Its logarithmic derivative $d=y'/y$ satisfies $d'+d^2=v-a$ there. This follows by testing locally against $\chi/y$. For a smooth translated cutoff $\eta$ supported on a length-three interval and equal to one on its middle unit interval,

   $$
   \int \eta^2d^2=\langle v-a,\eta^2\rangle+2\int d\eta\eta'
   \le K+\tfrac12\int\eta^2d^2+2\int|\eta'|^2 .
   $$

   The form bound makes $K$ uniform in translation. Thus $\int_x^{x+1}d^2$ is uniformly bounded sufficiently far out. In particular $|y(t)|/|y(x)|$ is bounded above and below by positive constants when $|t-x|\le1$ on that tail, by Cauchy–Schwarz. The same local comparison holds for $\rho$ under L.
2. If $D=\sup_k\int_k^{k+1}b^2<\infty$ for integer $k$, multiplication by $b^2$ is infinitesimally form bounded. On each unit interval $I$ use

   $$
   \sup_I |f|^2\le \|f\|_{L^2(I)}^2+2\|f\|_{L^2(I)}\|f'\|_{L^2(I)} .
   $$

   Multiply by $D$, sum and use Young's inequality. The bound for $b'$ follows from $|\langle b',|f|^2\rangle|\le2\|bf\|_2\|f'\|_2$ and the first bound with an arbitrarily small derivative coefficient. Thus $b'+b^2$ has the required form bound.

## 3. Necessity

Let $y_1,\ldots,y_N$ be the occupied orbitals with increasing energies $a_i$ and $w=\sum_i y_i^2=N\rho$. Positivity of the first orbital gives P. Choose $a_N<E<\inf\sigma_{\rm ess}(h)$. There is a $\delta>0$ such that

$$
 q_h[f]\ge(a_N+\delta)\|f\|_2^2 \tag{2}
$$

for all $H^1$ functions supported sufficiently far outside a compact interval. Indeed the spectral projection below $E$ has finite rank. Its operator norm on functions supported outside $[-r,r]$ tends to zero by the $L^2$ tails of a finite orthonormal basis. Apply the lower bound of $h$ on this projection and $E$ on its complement.

No occupied eigenfunction can have two zeros on the same sufficiently remote tail, since cutting it down to the interval between the zeros gives an $H^1$ function of Rayleigh quotient $a_i$, by testing the weak equation with that restriction extended by zero. Thus the first fact in Section 2 applies to each orbital near each end. There $b=\sum_i(y_i^2/w)(y_i'/y_i)$, so L follows by convexity and local regularity on the remaining compact interval.

On the right take $\chi$ zero up to $x$, linear from zero to one on $[x,x+1]$, then one. Using $\chi^2 y_i$ as a form test gives

$$
 q_h[\chi y_i]-a_i\|\chi y_i\|_2^2=\int|\chi'|^2y_i^2 .
$$

This identity remains valid for the noncompact test by $H^1$ approximation and continuity. Sum and apply (2) to obtain $\delta\int_{x+1}^\infty w\le\int_x^{x+1} w$. The unit-interval comparison following from L bounds the last integral by a constant times $w(x)$. Adding that interval and reflecting on the left proves T.

## 4. Exhaustion that keeps all occupied orbitals

Assume P, L and T. Write $w=N\rho$, $u=\sqrt w$. For positive integers $r$ let $I_r=(-r,r)$, $m_r=\int_{I_r}\rho$, $p_r=\rho/m_r$ on $I_r$ and $w_r=Np_r$. The profile $w_r$ is in $H^1(I_r)$, has mass $N$, and is positive on the closed interval. By the bounded-interval theorem cited in Section 1, rescaled from the unit interval with interaction zero, it is the sum of squares of the first $N$ real orthonormal eigenfunctions $y_{ir}$ of a common potential $v_r\in (H^1(I_r))^*$. The form domain for a single particle is $H^1(I_r)$. Shift $v_r$ so that the eigenvalues satisfy $a_{1r}<\cdots<a_{Nr}=0$.

The total kinetic energy is bounded uniformly as $r\to\infty$. To see this, compare with the orthonormal trial family

$$
 \sqrt{p_r(x)}\exp\!\left(2\pi i j\int_{-r}^x p_r(s)\,ds\right),\qquad 0\le j<N.
$$

The cumulative probability change of variable proves orthogonality. The trial density is exactly $w_r$, so the potential terms cancel, including any endpoint terms. The variational principle for the sum of the lowest $N$ eigenvalues gives

$$
 \sum_i\|y_{ir}'\|_2^2
 \le N\|(\sqrt{p_r})'\|_2^2+4\pi^2\sum_{j=0}^{N-1}j^2\int_{I_r}p_r^3=O(1)
$$

since $m_r\to1$ and $\sqrt\rho\in H^1(\mathbb R)\subset L^\infty$.

A subsequence converges locally uniformly and weakly in $H^1$ on each compact interval to $y_i$. The limits belong to $H^1(\mathbb R)$ by the uniform energy bound and exhaustion. Extension by zero **for the $L^2$ comparison only** gives strong $L^2(\mathbb R)$ convergence by domination, since eventually $|y_{ir}|^2\le2w$. Thus the limits are orthonormal and $\sum_i y_i^2=w$ pointwise.

**Bound on the energy spread.** If the spread diverged along a subsequence, some adjacent gap $a_{k+1,r}-a_{kr}$ would tend to infinity after further extraction. For $i\le k<j$, (1) tested against a fixed compactly supported smooth $\chi$ gives

$$
 |a_{jr}-a_{ir}|\,\left|\int\chi y_{ir}y_{jr}\right|
 \le \|\chi'\|_\infty\|W_{ij,r}\|_1=O_\chi(1).
$$

Consequently $y_i y_j=0$ everywhere across the split. The sets where the first and the second group have positive sums of squares would be disjoint nonempty open sets covering $\mathbb R$. This contradicts connectedness and P. We may therefore take $a_{ir}\to a_i$ with $a_1\le\cdots\le a_N=0$.

## 5. Recovering the common potential and the spectral order

Put $F_{ir}=y_{ir}/\sqrt{w_r}$ on the boxes and $F_i=y_i/u$ on the line. Both vector fields have unit length. On compact subsets the Wronskians converge uniformly along a further subsequence to those of the limits. Indeed (1) gives locally uniformly bounded derivatives, the kinetic estimate gives bounded $L^1$ norms, and weak convergence identifies any limit. Expanding the Wronskians gives

$$
 F_{ir}'=\frac{\sum_j W_{ij,r}F_{jr}}{w_r},
 \qquad
 F_i'=\frac{\sum_j W_{ij}F_j}{w}. \tag{3}
$$

The right sides are continuous. The denominators stay positive on each compact set, so the derivatives converge locally uniformly. In particular the orbitals converge strongly in $H^1_{\rm loc}$ since $\sqrt{w_r}=u/\sqrt{m_r}$.

Multiplying the equations $y_{ir}''=(v_r-a_{ir})y_{ir}$ by $F_{ir}$ and summing in the interior gives

$$
 v_r=b'+b^2+U_r,\qquad
 U_r=\sum_i a_{ir} F_{ir}^2-|F_r'|^2 .
$$

Here $(\sqrt{w_r})'/\sqrt{w_r}=b$. The product rule uses $F_r\cdot F_r'=0$ and $F_r\cdot F_r''=-|F_r'|^2$ in distributions. All divisions are local by strictly positive $H^1$ functions. This avoids taking any limit of the boundary terms.

Define

$$
 U=\sum_i a_i F_i^2-|F'|^2,\qquad v=b'+b^2+U . \tag{4}
$$

We have $U_r\to U$ locally uniformly. To bound $U$ globally before making any assumption on the spectrum, use (1) for the limits. The Wronskians vanish at both ends by integrability. Hence on the right

$$
 |W_{ij}(x)|\le |a_j-a_i|\int_x^\infty |y_i y_j|
 \le |a_j-a_i|\int_x^\infty w .
$$

Use the left integral on the other end. By T and (3), $F'$ is bounded, so $U$ is bounded. Section 2 now proves that $v$ belongs to the required infinitesimal form class. The associated form $q_h$ is closed and bounded below on $H^1(\mathbb R)$ by the small form bound.

Passing to the limit against compactly supported tests gives the eigenvalue equations for $y_i$ with potential (4). Indeed the singular part $b'+b^2$ is fixed on each such support and the orbital convergence is strong in local $H^1$. Density extends the equations to all form tests. The eigenvalues are distinct by Section 2. To retain their order in the spectrum use the finite-box inequality, for every fixed smooth compactly supported $f$ and all sufficiently large $r$,

$$
 q_{h_r}[f]\ \ge\ \sum_{i=1}^N a_{ir}|\langle y_{ir},f\rangle|^2 .
$$

All the omitted levels are nonnegative because the top occupied level was shifted to zero. The limit gives the same inequality for $h$ on the full form domain. In particular $q_h\ge0$ on the orthogonal complement of the $N$ orbitals. Equality on that complement is possible only for the zero vector, since equality would put the vector in the kernel by the spectral theorem on the reducing complement and zero is simple. At this stage a continuum starting at zero still has to be excluded.

## 6. Strict binding at the top occupied level

First each occupied orbital has only finitely many zeros. Otherwise select $N+1$ disjoint nodal intervals with finite endpoints for this orbital. Its restrictions extended by zero span a subspace of dimension $N+1$ on which $q_h[f]=a_i\|f\|^2\le0$. For distinct intervals the cross terms vanish since the functions have zero product and derivatives on disjoint interiors. This contradicts strict positivity on nonzero vectors of the complement just established. This argument does not assume that zero is below the essential spectrum.

We prove $U(x)\to0$ on the tails, with $U$ as in (4). Work first on the right and choose signs of all $y_i$ positive there. For $i<N$, (1) and the zero Wronskian limit give

$$
 \frac{d}{dx}\log\frac{y_i(x)}{y_N(x)}
 = - (a_N-a_i)\,\frac{\int_x^\infty y_i(t)y_N(t)\,dt}{y_i(x)y_N(x)} .
$$

The fraction is bounded below by a positive constant, using just $[x,x+1]$ and the unit-interval comparison for each orbital in Section 2. That comparison applies because (4) already has the small form bound and the zeros have been controlled. Hence the lower orbitals divided by the top orbital decay at least exponentially. Reflect the coordinate and choose signs afresh for the left end. Consequently $F_i\to0$ for $i<N$. For $i\ne j$ the bound on $W_{ij}/w$ in Section 5 can now be sharpened on the right to

$$
 \frac{|W_{ij}(x)|}{w(x)}
 \le C |a_j-a_i|\sup_{t\ge x}|F_i(t)F_j(t)|\longrightarrow0
$$

and likewise on the left. Equation (3) gives $F'\to0$ and $a_N=0$ gives $U\to0$. For $N=1$ these statements hold directly.

It remains to control the exterior form of $b'+b^2$. If $f$ is smooth and compactly supported in the right tail, put $g=f/u$. Then

$$
 q_h[f]=\int |f'-bf|^2+\int U|f|^2
         =\int w|g'|^2+\int U|f|^2 .
$$

With $M(x)=\int_x^\infty w$, integration by parts and T give

$$
 \int w|g|^2=2\operatorname{Re}\int M\bar g g'
 \le 2C\left(\int w|g|^2\right)^{1/2}
          \left(\int w|g'|^2\right)^{1/2}.
$$

Thus on either exterior half-line sufficiently far out, for any fixed $\epsilon>0$,

$$
 q_h[f]\ge \left(\frac{1}{4C^2}-\epsilon\right)\|f\|_2^2 .
$$

Approximation gives the same bound for form functions cut off there.

For completeness, if the spectral projection up to some $d<1/(4C^2)$ had infinite rank, choose an orthonormal sequence in it. The form bound gives a uniform $H^1$ bound, so local compactness and weak $L^2$ convergence to zero give vanishing mass on each fixed compact set. Use smooth real cutoffs $\chi_0^2+\chi_1^2=1$ with $\chi_0$ compactly supported, $\chi_1$ supported in the exterior and both derivatives compactly supported. The identity

$$
 q_h[f]=q_h[\chi_0 f]+q_h[\chi_1 f]
       -\int (|\chi_0'|^2+|\chi_1'|^2)|f|^2
$$

follows by the product rule, with the potential terms adding exactly, first for test functions and then by continuity. The interior term is bounded below by the form lower bound times its vanishing mass, and the cutoff cost tends to zero. The exterior lower bound contradicts the upper bound $d$ if $\epsilon$ is small enough. Hence $\inf\sigma_{\rm ess}(h)\ge1/(4C^2)>0$. All occupied levels are strictly bound. This proves the criterion.

## 7. Distinguishing the conditions

* For $\rho(x)=e^{-2|x|}$, L holds and T holds with $C=1/2$. Hence every finite $N$ is possible. At $N=1$ the shifted potential is $1-2\delta_0$ and the exterior bound is sharp.
* A normalized Gaussian meets P and T but violates L. The usual confining oscillator is excluded by the required form bound.
* The normalized density proportional to $(1+x^2)^{-1}$ meets P and L but violates T because the tail-to-density ratio grows like $x$. A threshold eigenstate alone would not give the requested binding.
* A normalized density proportional to $x^2e^{-2|x|}$ has finite kinetic energy but vanishes at zero. The lowest orbital precludes that node.

The results concern the one-dimensional, spinless, noninteracting realization specified in PC-3712. No assertion is made about general interacting systems or higher-dimensional inverse problems.
