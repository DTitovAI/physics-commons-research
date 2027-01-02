# Shifted Gaussian contact lemma

This lemma supplies the additional estimate in [the physical theorem](physical.md). The finite sign test uses integer enclosures and [the pinned interpolation engine](https://github.com/DTitovAI/physics-commons-research/blob/9a2e46f41a9481d1f8f8376e7424acf1e149ef06/pc-6135-morse/verify.py). [Part II, §§2–5](https://github.com/DTitovAI/physics-commons-research/blob/9a2e46f41a9481d1f8f8376e7424acf1e149ef06/pc-6135-morse/certificate.md) specifies the infinite interpolation theorem and bounds used here. Below we supply the new input, its bounds and the sign checks. The parameter-dependent input has a genuine tail at every shell.

## 1. Statement

For all $.98\le d\le1$ and $1.11\le R\le1.15$, set
$$
 F(s)=-e^{-25(d\sqrt s-R)^2}/3,\quad p=\tfrac16\sum_z'n F'(n),
 \quad W(s)=h e^{-8(s-1)}+k e^{-4(s-1)}+F(s),\qquad
 h=1/(2Q_8),\quad k=(p-4)/(4Q_4),
$$
where $n=|z|^2$ on the unit triangular lattice and $Q_t=\sum_z'n e^{-t(n-1)}/6$. Thus $\sum' nW'(n)=0$. Define $\mathcal N$ as the positive integers congruent modulo 36 to one of
$$
 0,1,3,4,7,9,12,13,16,19,21,25,27,28,31 .
$$
It contains all positive squared norms of this lattice by reduction of $i^2+ij+j^2$ modulo 36. In the planar Fourier convention with phase $-2\pi i x\cdot\xi$, put $\rho=\sqrt3/2$ and let $\mathcal T\Phi(\rho|\xi|^2)$ denote the transform of $\Phi(\rho|x|^2)$.

**Lemma.** There is a real radial Schwartz comparison with both $W-\Phi$ and $\mathcal T\Phi$ nonnegative on $[0,\infty)$, having double zeros at all points of $\mathcal N$. The first slack is strictly positive everywhere else, including zero. The second vanishes at zero.

Indeed, after solving the simultaneous interpolation conditions, Poisson summation at $\Lambda/\sqrt{\rho}$ and its isometric dual gives $\Phi(0)+\sum_z' W(n)=\mathcal T\Phi(0)$. Applying it with scaled profile $\Phi(t s)$ and differentiating at $t=1$ gives $\sum_z'nW'(n)=-\mathcal T\Phi(0)$. This proves the exact Fourier contact at the origin, even though $F$ has a singular derivative there. Only the Schwartz comparison enters Poisson summation. For arbitrary points $x_i$ set $s_{ij}=\rho|x_i-x_j|^2$. The exact identity
$$
 \sum_{i\ne j} W(s_{ij})-N\sum_z' W(n)
 =\sum_{i\ne j}(W-\Phi)(s_{ij})+\sum_{i,j}\Phi(s_{ij})                  \tag{25}
$$
now gives nonnegative excess by the Fourier sign.

## 2. Inputs independent of the grid

Write $p=F'(1)+t$. The next two shells have squared norms 3 and 4 and multiplicity six each. The remaining contribution to $t$ is in $[0,10^{-17}]$. In fact for $n\ge7$,
$$
 25(.98-1.15/\sqrt7)^2>7.4,\quad
 0<F'(n)\le(25/3)e^{-7.4n}.
$$
Use multiplicity at most $16n$ and sum from 7 with ratio at most $(8/7)^2 e^{-7.4}$. The first two terms $3F'(3)+4F'(4)$ together with that remainder are below $1/40$, using $.98\sqrt3-1.15>.54$ and $25(1.96-1.15)^2>16$. Since $.11\le R-d\le.17$, endpoint evaluation of $x e^{-25x^2}$ gives $F'(1)<-1/40$. Its magnitude is below $.72$ by its global maximum after multiplication by $25d/3$. Hence $-.72<p<0$. The first-shell jet in the script uses the exact alternative expression
$$
 W'(1)=8h(Q_8-1)+4k(Q_4-1)-t.
$$
Omitting the positive $t$ from the pressure would give a derivative sum of $6t>0$ and force a strictly negative Fourier value at zero. This is a direct failure test for truncating the shift.

Use the same fixed terms, matrix inverses and bases as in Part II §§2–3 linked above. More precisely, the inputs are $W(1),W'(1)$ followed by
$e^{\tau n}(W(n),W'(n))$ for the nine contact indices 3 through 21, $\tau=.54\pi$. The Fourier jets are zero. The 20 numbers are enclosed on each parameter box. The derivative in this list is taken **before** weighting. The script checks the matrix bounds by the original product tests and checks the input norm, coefficient sums, signs and sizes of the slow terms by the original norm test. In particular the sum norm of the inputs is at most 40, the first and second adjustable groups including the origin pins are bounded by 390 and .99, and the magnitude of either slow amplitude is between .030 and .100.

For $s\ge23$ the exponent of the shifted term is at most $-13s$ since $\sqrt{23}>4.7$. Its first two derivatives in absolute value are at most $9 e^{-13s}$ and $220 e^{-13s}$ by direct differentiation. As $0<h\le1/2$ and $|k|<3$, the weighted sum $e^{\tau n}(|W(n)|+|W'(n)|)$ is below $24 e^{4-2.3n}$ for $n\ge25$. Its sum is below $10^{-15}$. In the infinite tail equations with weight $\sigma=.34\pi$ and $n\ge72$, even $2000 e^{4-2.9n}$ per index sums to less than $10^{-30}$. This includes the factor from dividing by the second-order product coefficient $>.15$ and adding $(\sigma-\delta_n)W(n)$, $|\delta_n|<3$, in Part II §3. Also $|(e^{\sigma s}W)''|<112 e^{4-2.9s}<10^{-12}$ on $s\ge23$. See [independent.py](independent.py) for the numerical inequalities.

Thus the same contraction argument restores the discarded infinitely many contacts with total tail coefficient norm below $4\cdot10^{-17}$ and a head change below $10^{-8}$. As in [the local lemma, §4](window.md), after removing the positive slow product the weighted second derivative bounds are .031 above 23 and .001 above 31. The positive slow product divided by the squared distance to a nearest contact exceeds $.030\cdot.68$ on $[23,33.5]$, and $.030\cdot.05$ beyond. Both exceed half the applicable second derivative bound. At 23 choose the neighbor 25. This gives the asserted strict signs away from contacts on the entire half-line above 23.

## 3. Compact interval verification

[ljg.py](ljg.py) rebuilds the tables of Part II including their error allowances. The weighted slacks tested on $[0,23]$ are $e^{\sigma s}(W-\Phi)$ and $e^{\sigma s}\mathcal T\Phi$. The new term is evaluated by outward integer square roots and exponentials. For $z=\sqrt s$, $u=\sigma-25d(dz-R)/z$, the first two derivatives of $e^{\sigma s}F$ are its value times $u$ and $u^2-25dR/(2sz)$, respectively. The first real cell touching zero uses only values.

The initial parameter box covers the closed rectangle in §1. The following tests operate on every closed spatial cell, with the exact contacts obtained above.

* Prove positive values by interval evaluation or the midpoint Taylor lower bound with the interval second derivative over the cell. At the Fourier origin a positive slope suffices.
* Within $1/4$ of a positive contact the program may instead check positive second derivative on every cell between the contact and the far edge of the tested cell, including the tested cell itself. Each uses its own error radius. Taylor's theorem at the double zero then proves strict positivity off the contact.
* Bisect the larger parameter interval when a test remains unresolved. All input checks must pass on the box or it must itself be subdivided. When a sign has already been proved on a parent, both closed children inherit that proof. Failure at the depth limit aborts the run.

The [fine cover](ljg.txt) and [second cover](ljg-coarse.txt) start with 1,472 and 736 spatial cells per side respectively. They use one implementation at two grid sizes. The number of reported sign boxes includes signs accepted at internal nodes. Their union covers a continuum. [Rational side checks](independent.txt) use a separate program and do not duplicate the Fourier interpolation.

## 4. Derivative repair and regression tests

The earlier input followed two different derivative conventions. Let $G(s)=e^{\tau s}F(s)$. At the nine nodes from 3 through 21 the shifted derivative entry must be
$$
 G'(n)-\tau G(n)=e^{\tau n}F'(n).
$$
The old code used $G'(n)$ and so its curvature checks could not establish contact. Those two runs are withdrawn. The other two exponential terms and the pressure-based jet at 1 use the correct convention. The separate two-exponential program [window.py](window.py) has no shifted term.

The corrected [program](ljg.py) checks contacts before it uses curvature on any parameter box. It also checks nine fixed parameter pairs, the Cartesian product of both endpoints and the midpoint of each parameter interval. It evaluates the two finite profiles directly by complex interval sums using the uncompressed frequency map. At 1 through 21 in $\mathcal N$ it checks the real residual and derivative against independent unweighted evaluations of $W$ and $W'$. For each of the remaining 19 finite nodes through 67 it checks the zero target jets of the truncated profile and bounds the omitted weighted data by $10^{-15}$ per entry. The sum bound and the restoration of the remaining infinite contacts are analytic (§2). It checks both finite Fourier jets at all 29 positive nodes. At zero the finite Fourier residual must intersect $[-10^{-15},10^{-15}]$ as a diagnostic.

Separately the program evaluates the full interval enclosures, including the Taylor errors in §3, at each of the ten positive nodes in the compact cover. For either weighted slack $S$ it requires that both $e^{-\sigma n}S(n)$ and $e^{-\sigma n}(S'(n)-\sigma S(n))$ enclose zero. It also requires the full enclosure of $\mathcal T\Phi(0)$ to contain zero. These tests check consistency. Exact contact follows from interpolation and pressure cancellation as in §1. At $d=1,R=1.15$ a negative control reintroduces the old term and detects both the derivative mismatch at 3 and the nonzero finite Fourier origin. The [fine run](ljg.txt) checks 208 parameter boxes or points including nine controls, with 100 parameter leaves and 3,250 sign boxes. The [coarse run](ljg-coarse.txt) checks 720 including nine controls, with 356 leaves and 1,997 sign boxes.
