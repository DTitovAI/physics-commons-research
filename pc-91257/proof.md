# Circular atomic lines can hide a radial displacement of order at least $(\log L/L)^{7/9}$

Denis Titov (DTitovAI) · PC-91257

## 1. Result and strategy

**The proposed upper bound is false.** In the model of [PC-91257](https://openrsi.foundation/openrsi-physics/commons/p/PC-091257/) there is an absolute $c>0$ such that, with $L=\log(1/\varepsilon)$,
$$
 \omega(\varepsilon)\ \ge\ c(\log L/L)^{7/9}
$$
for every sufficiently small positive $\varepsilon$. This answers the yes/no question. The optimal exponent between this result and the proposers' upper estimate is left open.

More precisely, for all large integers $N$ we construct two probability laws with second moment $3/5$ on $[0,1]$ whose first $N$ lowest radial energies (one in each angular sector) agree exactly and whose radial transport distance is at least $cN^{-7/9}$. We use the permission to put mass on spherical shells. No additional observations or free changes of the Hamiltonian are used.

[Zhang and Cui](https://github.com/DelicateNorman/circular-line-resolution/blob/5fe6d76ebfa9dfa3d89954694cff74b70f536b8a/proof.md) (ZC) give bounds with exponents $1$ and $2/3$, and prove injectivity for exact lines. [Sun](https://github.com/DavetheSlayer/physics-commons-solutions/blob/29ca134e40f8ff06e3e84b69dafc3c04a856a970/pc-91257/proof.md) gives outer and sign-restricted results and examines the expansion in the energy shift. We use the Volterra representation and moment idea of ZC, the expansion as in Sun §5, and the antipodal matching principle as in ZC. The new ingredient is a quantitative separation of **two** coefficient polynomials by derivative jumps at spectator shells. This gives a very small cost of compensating changes in the core for a long interval of angular momenta. A differential equation lifts that compensation to exact isospectrality on this interval. Only the remaining low levels use antipodal matching.

## 2. Uniform facts about the levels

Write $V(r)=-2\int 1/\max(r,s)\,d\mu(s)$, $\ell_n=n(n-1)$ and $E_n$ for the lowest Friedrichs energy of $-\partial_r^2+\ell_n/r^2+V$. The simple ground state, regular at zero, is normalized here by
$$
 u_n=r^n w_n,\qquad w_n(0)=1,\qquad f_n=u_n^2,\qquad
 \delta_n=E_n+1/n^2 .
$$
We will only need potentials bounded at zero for each fixed construction. The tail coincides with the Coulomb tail, so negative spectrum exists by testing on long intervals far out, and the lowest state is isolated, simple and positive by the half-line ground-state theorem. Under any finite-dimensional bounded potential perturbation it depends smoothly locally, and
$$
 {\rm d}E_n[h]=\frac{\int f_n h}{\int f_n}.
 \tag{1}
$$
For example the local eigenprojection follows by a resolvent Neumann series on a small circle about the level. Differentiating its eigenvalue equation gives (1).

For laws as above with at least a fixed positive mass at $1$, uniformly for large $n$,
$$
     (c_0/n)^{4n}\le\delta_n\le(C_0/n)^{4n}.                 \tag{2}
$$
Here and below constants are independent of $N$ and of the laws in the construction. The upper bound holds without the mass condition. Indeed the point Coulomb ground state $r^n e^{-r/n}$ has energy $-1/n^2$ and squared norm $(2n)!(n/2)^{2n+1}$. Comparison and this trial function give the upper bound since $0\le V+2/r\le 2/r$ is supported in $[0,1]$. For the lower bound the variational principle gives $\delta_n\ge\int (V+2/r)f_n/\int f_n$. The numerator is at least $e^{-Cn}$ on using just $[1/4,1/2]$. Indeed the shell at 1 contributes a fixed positive lower bound there and
$$
 w_n(r)=1+\int_0^r dt \int_0^1 du\, t u^{2n}(V(tu)-E_n) w_n(tu)       \tag{3}
$$
gives $w_n=1+O(1/n)$ on $[0,1]$. This follows by iteration using $2/u+t/n^2$ in place of $t|V(tu)-E_n|$. Up to $8n^2$ it gives $|w_n|\le\exp(r/n+r^2/[2n^2(2n+1)])$. Beyond $8n^2$, $u_n''\ge u_n/(4n^2)$ for large $n$ by the upper bound in (2). Comparing with the exponential of slope $-1/(2n)$ starting there bounds the tail by that exponential, by positivity and decay. Thus $\int f_n\le e^{Cn}n^{4n}$, proving (2).

## 3. Two coefficient polynomials

Take $M=N^{1/3}$ and $m=\lceil D N^{1/9}\rceil$ for a sufficiently large **fixed** constant $D$ determined below. For arbitrary real coefficients on $m\le n\le N$ use
$$
 P_j(r)=\sum a_n\delta_n^j r^{2n},\qquad
 F=\sum a_n f_n,\qquad G=\sum a_n E_n f_n .
$$
Use the norm $\|P\|_s=\sup_{0<r\le1}r^{-s}|P(r)|$ with $s$ a large fixed even integer. Normalize nonzero coefficients by
$$
                     \max(\|P_0\|_s,\|P_1\|_s)=1.              \tag{4}
$$
Two elementary bounds are important.

* For a polynomial $\sum b_n r^{2n}$ of degree at most $2K$ and norm at most 1, with $2n\ge2s$, one has $|b_n|\le(CK/n)^{2n}$ for an absolute $C$. Divide by $r^s$ and use evenness on $[-1,1]$. On $|z|=\rho=n/(4K)$ the resulting polynomial is bounded by $\exp(2K\rho)$, by the Joukowski map and $|z\pm\sqrt{z^2-1}|\le \rho+\sqrt{1+\rho^2}$. Indeed for a degree $d$ polynomial $p$ bounded by one on the interval, $w^{-d}p((w+w^{-1})/2)$ is bounded by one for $|w|\ge1$ by the maximum principle. Cauchy's coefficient bound proves the claim.
* By this estimate on $P_0$ and (2), $|a_n\delta_n|\le(C N/n^3)^{2n}$. Choose a fixed $K_0$ so large that the tail $n>K_0 M$ is bounded term by term by $4^{-2n}$. The polynomial left in $P_1$ after cutting off this tail has norm at most 2. Applying the coefficient estimate again gives
$$
     |a_n\delta_n|\le 2(C_1 M/n)^{2n}\quad(n\le K_0M).
 \tag{5}
$$
Hence $|a_n\delta_n^2|\le 2(C_2 M/n^3)^{2n}$ in the same range. Choose $D$ so large that $C_2/D^3<1/4$. We have proved
$$
 \sum_{n=m}^N |a_n|\delta_n^2\le C e^{-c m},\qquad
                 \sup_{j\ge2}\|P_j\|_s\le C e^{-c m}.          \tag{6}
$$
The tail here uses $\delta_n\le1$. No coefficient bound is inferred from approximate data.

Put $b=\eta N^{-2/3}$ with a sufficiently small fixed $\eta>0$. By (5) and the **lower** bound in (2), for $n\le K_0M$,
$$
      |a_n| b^{2n}\le 2(C_3 M n b)^{2n}\le 2(C_3 K_0\eta)^{2n}.
$$
For $n>K_0 M$ use $|a_n| b^{2n}\le(CNb/n)^{2n}$. Take both bases below $1/2$. In particular for every signed core change $\dot\mu$ supported on $[0,b]$ of mass zero and total variation at most one, its potential $\dot V$ vanishes beyond $b$ and $|\dot V(r)|\le2/r$. Therefore
$$
                \left|\int F\dot V\right|\le C e^{-c m}.        \tag{7}
$$
This estimate is in the dual normalization (4), and uses the bound on $w_n$ from (3).


## 4. Observing the two polynomials through squared solutions

For $s$ fixed sufficiently large, (4) implies
$$
 \max(\|F-P_0\|_s,\|G-P_1\|_s)<1/4.                         \tag{8}
$$
We also need the derivative bounds
$$
 \|r F'\|_s+\|rG'\|_s=O(N^2),\qquad
 \left\|(F/r^s)'\right\|_\infty+\left\|(G/r^s)'\right\|_\infty=O(N^2).
 \tag{9}
$$
Here the first bound alone would lose a factor $1/r$ near zero. We give details to justify uniform sampling.

Use multiplication of radii as convolution of measures on $(0,1]$ and write $J(dy)=4\log(1/y)\,dy/y$. Then $\int y^{2n}dJ=1/n^2$. In the weighted variation norm $|A|_s=\int y^s\,d|A|$ convolution is submultiplicative. With $\delta_x^{\rm pt}$ a unit point measure, form the measure-valued series
$$
 B_r(z)=\delta_1^{\rm pt}+
 \int_0^r dt\int_0^1du\,\delta_u^{\rm pt}*
 t\big[(V(tu)-z)\delta_1^{\rm pt}+J\big]*B_{tu}(z).
$$
Define this by iterated integrals of measures (or by pairing against tests). Use the sum of coefficient norms for a series in $z$. A single step has majorant
$$
 A_s=\int_0^1u^s(2/u+1+4/s^2)\,du=O(1/s)
$$
per unit $t$, so iteration gives the exponential majorant $e^{A_s r}$. The moment of $B_r(\delta_n)$ against $y^{2n}$ is exactly (3). For $B_r*B_r=\sum_j z^j B_{r,j}$ the sum of norms after subtracting the constant unit measure is at most $e^{2A_s r}-1$. The sum of the norms of the first radial derivatives is at most $2 A_s e^{2A_s}$, by taking the outer upper limit in the integral. These bounds also follow as bounds on increments, sufficient for Lipschitz estimates.

For $F$ integrate $P_j(ry)$ against $B_{r,j}(dy)$ and sum over $j$. For $G$ do the same with
$$
          P_{j+1}(ry)-\int P_j(ryx)\,dJ(x)
$$
in its place. These identities follow by the finite $n$-sum and absolute convergence. Since $|J|_s=4/s^2$, (4) and (6) imply (8) on fixing $s$ large, for example $s=100$. For (9), after division by $r^s$ the test polynomials are $P_j(r)/r^s$ of degree at most $2N$ bounded on $[-1,1]$. The classical Markov polynomial inequality bounds their derivatives by $4N^2$ times their norm. All dilations in the formula have factor at most one and the accompanying weights $y^s$ or $(yx)^s$ are precisely those in the variation bounds. This proves (9).

We record a higher derivative consequence for potentials on a uniform grid of spacing $N^{-5}$ (a factor two in the spacing is immaterial). Suppose $V$ is continuous with derivatives through order five on the closed cells taken from each side, bounded by a fixed polynomial in $N$ on $r\ge N^{-5}/4$. Then on those cells the one-sided derivatives of $F$ through order seven are bounded by a fixed polynomial in $N$. Indeed, for $p$ a fixed polynomial in $\ell_n,E_n$, apply the same formulas to $\sum a_n p(\ell_n,E_n) f_n$. Factors $\ell_n$ act on each coefficient polynomial by $(r\partial_r/2)(r\partial_r/2-1)$, and factors $E_n$ by shifting $j$ once and subtracting the convolution with $J$. Repeated Markov estimates give polynomial bounds for this sum and its first derivative. The second derivative on a whole cell of length comparable to $N^{-5}$ is polynomially bounded as well. Use
$$
        f_n'''=4Q_n f_n'+2Q_n'f_n,\qquad
        Q_n=V+\ell_n/r^2-E_n                                  \tag{10}
$$
to bound the third derivative of each such sum first, and estimate the second at some point from the first by the mean value theorem, then everywhere by integration. On the left of the first positive grid point restrict to its adjacent half-cell, whose lower end is $N^{-5}/4$. Successive derivatives of (10) now give the asserted bounds, involving only a fixed list of polynomials $p$. This step avoids taking absolute values of the possibly very large individual $a_n$.

## 5. Reading the energy at shells

Use grid points $x=j/(2N^5)$ for $1\le j<2N^5$. Suppose the law gives each such point mass at least $c N^{-5}$, and between knots has a smooth density with the above polynomial bounds on the resulting potential. All atoms in $(0,1)$ are on the grid. Thus
$$
           J_1=[V']_x=2\mu(\{x\})/x^2\ge c'N^{-5},
$$
where brackets denote right minus left. Write $J_i=[V^{(i)}]_x$, $H=\sum a_n\ell_n f_n$, $Z=\sum a_n Q_n f_n=V F+H/x^2-G$ at $x$. The first two derivatives of $f_n$ are continuous. Direct differentiation of (10) gives
$$
 \begin{aligned}
 [F^{(5)}]&=8 J_1 Z+10J_1 F''+8J_2 F'+2J_3 F,\\
 [F^{(6)}]&=80J_1\sum a_n Q_n f_n'+8J_2 Z
      +28[(V')^2] F-112J_1 H/x^3\\
      &\hspace{18mm}{}+18J_2 F''+10J_3 F'+2J_4F .
 \end{aligned}                                                 \tag{11}
$$
For the second identity the first two terms before taking jumps are $4Q_n f_n^{(4)}+14Q_n' f_n'''$. Use $[f_n^{(4)}]=6J_1 f_n'+2J_2 f_n$ and $[ (Q_n')^2]=[(V')^2]-4J_1\ell_n/x^3$. On either side,
$$
      \sum a_n Q_n f_n'=F'''/4 - V' F/2 + H/x^3 .
$$
Consequently the coefficient of $J_1 H/x^3$ after substitution in the second line of (11) is $-32$. We can recover $Z$, then $H$, then **$G$** at the knot from the two one-sided lists of derivatives of $F$ through order six, with cost at most a fixed polynomial in $N$. All coefficients here may depend on the current law. Only the uniform bound on these coefficients is used to infer smallness of $G$ from small jets of $F$.

## 6. A finite list of admissible potential directions

Let $h=\exp(-\sqrt m)$ and fix a nonnegative smooth bump of integral one supported on $(-1,1)$. Write $\psi_z$ for its translate to $z$ rescaled to radius $h^8$, still of integral one. For each interior knot use the fourteen centers $z=x\pm jh$, $1\le j\le7$. Introduce a common reference center $h$. Our directions are
$$
 B_z=\psi_z-\psi_h\,\frac{\int r^2\psi_z(r)\,dr}{\int r^2\psi_h(r)\,dr}.
$$
Here $B_z$ denotes an ordinary potential, distinct from the series in §4. For large $N$ every support lies inside $(0,1)$ away from the grid points, since $h=o(N^{-j})$ for every fixed $j>0$. Each direction is the exact potential of the smooth signed charge
$$
                  \beta_z(r)\,dr=\tfrac12(r^2 B_z'(r))'\,dr.
$$
Indeed the potential has derivative twice the enclosed charge divided by $r^2$ and vanishes beyond the support interval. The signed mass is zero. Two integrations by parts give the signed second moment $\int r^2\beta_z(r)\,dr=-\int r^3 B'_z(r)\,dr=3\int r^2 B_z(r)\,dr=0$. Their fixed-order smooth norms grow at most like $e^{C\sqrt m}$ for each fixed order.

For every (4) we have
$$
              \max_z \left|\int B_z F\right|\ge h^8 .           \tag{12}
$$
Otherwise $F(z)$ at all fourteen probes per knot would be bounded by $h^8$ times a polynomial in $N$, by (9), the averaging radius and the bound $|\int\psi_h F|\le C(2h)^s$ with coefficient $O(h^{-2})$. One-sided Taylor interpolation at offsets $h,2h,\ldots,7h$ gives each derivative of order $k\le6$ at the knot bounded by a polynomial in $N$ times $h^{7-k}$. Indeed the Taylor remainder uses the seventh derivative bound, and after scaling each column by $h^k$ the interpolation matrix is fixed and invertible. The left side uses negative offsets. By (11) the same polynomial-times-$h$ bound holds for $G$ at all knots. Dividing by $x^s$ costs only a polynomial there. By (9) interpolation **between** knots, including the two end intervals by the nearest interior knot, now gives $\|F\|_s+\|G\|_s=o(1)$. This contradicts (4) and (8).

Thus a vector of core shifts as in (7) can be cancelled at the derivative level using coefficients of Euclidean norm at most $Ce^{-cm}h^{-8}$. In detail, set
$$
        A_{nz}=\int f_n B_z,\qquad v_n=\int f_n\dot V .
$$
Equation (12) implies full row rank. For all coefficient vectors $a$, by homogeneity of (7) and (12),
$$
          |a^T v|\le C e^{-cm}h^{-8}\|A^T a\|_2.
$$
Taking $a=(AA^T)^{-1}v$ bounds the norm of $A^T a$ as claimed. The normalizing denominators from (1) cancel row by row.


## 7. Exact nonlinear compensation and the low levels

Choose $m+2$ grid points $r_i$ in $[b/2,b]$ with spacings at least $b/(4(m+2))$. This is possible since the mesh is $o(b/m)$. Use the sphere
$$
 {\cal S}=\{a\in\mathbb R^{m+2}:\ \sum a_i=0,\ \sum r_i^2 a_i=0,\ \sum|a_i|=1\},
$$
where $a$ now denotes core coordinates. This is antipodally homeomorphic by radial rescaling to $S^{m-1}$, since the two linear constraints are independent.

For each $a$ start with the following path of laws, $0\le t\le1$, prior to compensation.

* Put mass $1/10$ in the radial probability density $3r^2$ on $[0,1]$, and mass $1/10$ equally on the $2N^5-1$ interior grid points.
* Give the selected core sites additional masses $(|a_i|+t a_i)/10$.
* Split the remaining $7/10$ between $1/2$ and $1$ to make the second moment $3/5$.

The last split is independent of $t$ and continuous and even in $a$. Indeed the moment before the split is between 0 and $3/10$, and the contributions from allocating all $7/10$ to one endpoint are $7/40$ and $7/10$. Both assigned masses have a uniform positive lower bound. Every starting law at $t=0$ agrees with its antipodal partner. The derivative of the uncompensated path has mass zero, second moment zero and total variation $1/10$ and is supported in the core.

Add $\sum_z y_z(t)\beta_z(r)\,dr$ to the path, starting at $y=0$. For $\|y\|_2\le e^{-m^{3/4}}$, the density added and its first five derivatives have sup norms at most $N^{O(1)} e^{-m^{3/4}+C\sqrt m}=o(1)$. Every added term vanishes for $r<h/2$. On its support the initial continuous density is at least $3h^2/40$, which dominates the displayed bound since $m^{3/4}$ dominates $\sqrt m$ and $\log N$. Thus positivity, both constraints, all knot masses and the lower mass at 1 persist. On the truncated cells used in §4 the potential derivative formula $V'=2\mu([0,r])/r^2$ gives the required uniform polynomial bounds there. The initial continuous density vanishes quadratically at zero and all other components stay a positive distance away for each fixed $N$. This gives bounded potentials including at zero.

At each point evaluate $A,v$ in §6 for the **current** law with $\dot V$ from just the uncompensated change, and solve
$$
             y'=-A^T(AA^T)^{-1}v,\qquad y(0)=0 .              \tag{13}
$$
This is a continuous finite-dimensional vector field, locally Lipschitz in $y$ with continuous dependence on $a$ for each fixed $N$. For example (3) gives smooth dependence of the regular normalization on the bounded potential parameters and the level, and row rank never drops in the ball. Local extensions near the parameter set can also be obtained by allowing the atomic weights to vary as real coefficients in bounded potentials. By §6 the speed is at most $Ce^{-cm+8\sqrt m}<\tfrac12 e^{-m^{3/4}}$ for large $N$. The solution therefore extends through time one and stays inside the ball. Equation (1) gives zero derivative of each $E_m,\ldots,E_N$ all along this path.

The resulting endpoint law $\mu_a$ depends continuously on $a$. Apply the classical Borsuk–Ulam theorem to
$$
                  a\longmapsto (E_1(\mu_a),\ldots,E_{m-1}(\mu_a)).
$$
For some $a$ this vector agrees at $a$ and $-a$. Their levels from $m$ through $N$ already agree because their starting laws coincide. This proves the asserted exact matching.

Before compensation the two endpoints differ by the atomic vector $a_i/5$. With the $r_i$ ordered and $A_i=\sum_{j\le i} a_j$, one has $\sum_{i=1}^{m+1}|A_i|\ge\frac12$ by taking differences, since the first and last outside sums are zero. Thus their transport distance is at least $b/(40(m+2))$. The two compensators cost at most $N^{O(1)}e^{-cm+C\sqrt m}$ in total variation, which also bounds the change in the integrated absolute cumulative difference. We obtain $W\ge cN^{-7/9}$.

Finally for $n>N$ the differences of the energies are at most $(C_0/n)^{4n}$ by (2). Hence all line errors, **including** the line $E_{N+1}-E_N$, are at most $2(C_0/N)^{4N}$ for large $N$. Taking $N=\lceil L/\log L\rceil$ makes this at most $\varepsilon=e^{-L}$ since $4N\log(N/C_0)/L\to4$. The ratio of the resulting lower bound to $\log L/L$ diverges. This concludes the disproof.

## Scope and references

The construction is existential, with finite controls at each accuracy. The conditioning of (13) in ordinary coordinates need not be favorable for numerical work. The model permits atoms and arbitrary laws depending on the accuracy. This argument gives no obstruction of this size on a fixed smooth family with uniform derivative bounds.

- X. Zhang and Z. Cui, [problem proposal #11253](https://github.com/OpenRSI-Foundation/physics-commons/issues/11253), [supporting analysis, version 5fe6d76](https://github.com/DelicateNorman/circular-line-resolution/blob/5fe6d76ebfa9dfa3d89954694cff74b70f536b8a/proof.md). Especially the trial and penetration bounds, lower construction and multiplicative integral kernels.
- H. Sun, [submission #12127](https://github.com/OpenRSI-Foundation/physics-commons/issues/12127), [proof, version 29ca134](https://github.com/DavetheSlayer/physics-commons-solutions/blob/29ca134e40f8ff06e3e84b69dafc3c04a856a970/pc-91257/proof.md), especially §§3–5. Our core has varying signs. The use of the second polynomial retains information lost by replacing all energies with Coulomb energies.
- For context on the distinction from ordinary linear moment matching, see [Sharper Bounds for Chebyshev Moment Matching, with Applications](https://arxiv.org/abs/2408.12385v3). For the related factorization theme see [Stable factorization of the Calderón problem via the Born approximation](https://arxiv.org/abs/2402.06321). Neither background paper is used as a spectral estimate here.

