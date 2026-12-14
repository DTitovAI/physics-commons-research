# Attempts to break the signed interval proof

This is an internal audit of [the revised argument](proof.md). The formal and numerical checks have limited scope. The analytic estimates for approximate solutions and their uniformity remain mathematical claims for review.

## Exact tests

### A. Keeping the spatial window fixed can invalidate (15)

Take the two-family flux $F(x,y)=(-x+x^2/2,\ y+y^2/2)$ near zero. Keep the first component zero and compare a shock from $e$ to $-e$ in the second component to the zero state. Its speed is one. At the starting observation time put the shock at the origin. One may extend the same shock further into the past. It is a legitimate small entropy solution with variation $2e$. Its primitive difference is a tent with opposite slopes of magnitude $e$. Every $P_N$ on an interval containing the tip equals $e$ times the longer of the two sides. A signed selection can discard the unfavorable side, and the favorable side already uses the full available positive or negative mass.

On $[-3/5,3/5]$ after time $1/5$, the ratio of the final to initial norm is exactly $4/3$. In (15) at $N=1$ a fixed-window version with $r=e$ would allow an error of order $e^2$ while the observed increase is $e/5$. These data meet the one-step size and local variation conditions. The same contradiction occurs for an arbitrarily short fixed step by moving the shock by that step length. For speed buffer two the prescribed base for the first experiment is $[-1,1]$ and the ratio is $4/5$. The proof uses a shrinking cone at every step.

### B. Discarding the cost of a switch reverses a sign

Take a stationary Burgers shock with left value $a>0$, right value $-a$ against zero. Add a decoupled genuinely nonlinear family of speed near two if desired. In the oriented notation of I.2 one has
$$
 x=-a,\quad y=a,\quad l=a/2,\quad d=-a/2.
$$
The relative flux sum $xl+yd$ equals $-a^2$ whereas $|xl|+|yd|=a^2$. There is no transverse discrepancy and no speed error. Thus the term $2H$ in (8) can be necessary with its full coefficient. Here $H=a^2$ and the bound is sharp. The term is paid once by the absolute divergence in (10). A calculation retaining only positive divergence would miss it.

### C. A growing number of intervals can be indispensable

Use $F(x,y)=(x^2/2,2y+y^2/2)$ around zero. Take a scalar smooth initial trace $x_0(\xi)=b\sin(2\pi m \xi)/m$, $y_0=0$, versus zero, where $m$ is a positive integer and $b>0$ is fixed small. For $0<t<1/(2\pi b)$ the characteristic map $\xi\mapsto\xi+t x_0(\xi)$ is increasing and fixes all zeros of $x_0$. Each positive or negative half-period retains absolute mass $B=b/(\pi m^2)$ by change of variables, as the integral of $t x_0 x_0'$ between two consecutive zeros vanishes. Hence the primitive takes values between zero and $B$ on $[0,1]$, up to a constant. Each tested increment is at most $B$ and total positive mass is $mB$. Selecting individual positive half-periods attains both bounds at their crossover, giving
$$
 P_N=\min(N,m)B,\qquad P=\sqrt m\,B .
$$
The maximizing count tends to infinity while the amplitude tends to zero. A fixed count cutoff is insufficient. This is why the final proof takes the mesh limit separately for each finite list, with a single smallness threshold chosen independently of the count.

### D. The borderline gain at a doubling cannot be allowed

The abstract sequence $p_k=2^{-k/2}$ has $p_k^2=2^{-k}$ and $p_k=\sqrt{2}\,p_{k+1}$ with $p_0>0$. Thus a non-strict estimate at $\sqrt2$ could not close the proof. In the revised argument $n$ short steps cost at most $(1+1/(5n))^n\le 5/4$. This is strictly smaller. It is the bound for the signed functional after enlarging the initial observation region. It is not a bound for the relative pointwise error of an arbitrary solution.

## Computations and scope

### Algebra

[Audit.lean](Audit.lean) contains fifteen auxiliary lemmas and theorems. [Compiler and axiom report](lean-report.json). The formal front theorem assumes the scalar bounds derived from the wave geometry. It proves the two inequalities in (8) for all real traces satisfying those assumptions, including zeros and reverse changes allowed by a rarefaction error. The other declarations include a weighted bound, a strict negative control, a cost combination, an arbitrary-length step estimate, and a conditional zero conclusion from the step and trace inequalities. In the front theorem the allowance $e+(c+f)t$ uses the sum of the two coefficients, consistent with the factor two in the proof. The moving-interval identity (G) is checked on any finite list of internal fronts for a piece of fixed incidence. The cancellation of an adjacent pair in an alternating list and the final signed-boundary inequality are checked as well. The reported dependencies use only propext, Classical.choice and Quot.sound. A formal statement accepting the analytical inequalities as hypotheses does not establish those hypotheses.

### Coupled waves

[collisions.py](collisions.py) uses the original system with flux
$$
 f(p,v)=(-v,-p+p^2/2).
$$
Its characteristic speeds are $\pm\sqrt{1-p}$. In coordinates $(q_1,q_2)=((p+v)/2,(v-p)/2)$ its diagonalized flux is $(-q_1+p^2/4,q_2+p^2/4)$. Both mixed coefficients equal $-1/2$ and both transverse pure coefficients equal $1/2$. The prescription in A gives $\alpha=(1/4,-1/4)$. The computations use the resulting nonlinear state $z=(q_1,q_2)/(1+p/4)$ and transformed flux $F(q)+vz/4$. Here $F$ denotes the diagonalized flux before the reciprocal change.

For an original shock chord $p\to P$ of family sign $\sigma=\pm1$ the speed is $s=\sigma\sqrt{1-(p+P)/2}$ and the other increment is $-s(P-p)$. Its transformed speed is $s(1+p/4)+v/4$. These formulas give a separate way to construct the comparison chords of either sign. For every physical chord in the test the program checks the Lax inequalities and Rankine–Hugoniot residual. It resolves collisions between the two incoming families using the two outgoing shock chords. The diagnostics cover only inputs for which this works, all within a short observation strip.

Forty-eight pairs include collections of nearly coinciding shocks, mixed orientations and narrow initial collections. The physical trackers have 6,696 internal interactions in all. Their superposition is partitioned at the additional crossings. Signed mass balance and the circulation of the common form are evaluated both on the internal segments and independently on the four outer sides. The residuals and ratios are in [collisions.txt](collisions.txt). The fixed-window ratio above one is expected in view of test A.

[cones.py](cones.py) rebuilds the signed norm by searching all possible last intervals in a dynamic program. For a polygonal primitive an extremum can be attained at knots. Within each fixed choice of affine pieces the endpoint constraints are order constraints, so the extreme points either pin an endpoint to a knot or identify consecutive endpoints ultimately pinned to a knot. The calculation compares identical windows and nested ones on the same shocks. The largest ratio on the 480 nested cones was about 1.000365. It also tests the additive numerator in (15) for individual counts, with the initial primitive reset to zero on the left. See [cones.txt](cones.txt). The numerical value does not estimate a universal constant. The radius in this diagnostic scales the generated shocks and is not a certified cap from the existence proof.

These two programs use floating-point arithmetic with checks for numerical residuals. They do not construct arbitrary rarefaction grids, resolve infinitely many vertices, or prove a uniform asymptotic estimate.

### Two-component cuts

[cuts.py](cuts.py) uses exact fractions and the first continuous hit of each threshold on each leg of a two-component polygonal primitive. It checks 3,657 cases, including simultaneous hits and rational near-ties. It tests the count, sup and variation costs of (17) and the local variation surplus of the averaged slope over every consecutive run of the refined partition. The [output](cuts.txt) concerns finite paths only. The proof of the general local bound uses ordered cell averages and the explicit two-edge allowance in II.2.

## What still merits specialist scrutiny

1. B1–B2 and C1 must apply uniformly to the particular finite approximations, including blended compressions, multiple vertices and restrictions to overlapping small domains.
2. The estimate of the normal flux variation uses a single relative translation for all the chosen paths. It must precede the supremum over interval counts. Its error may depend on the fixed count.
3. The signed balances in I.3, especially the moving edges of the same-family windows and their cost at vertices, must survive for arbitrary numbers of interactions. The formal scalar argument alone does not imply these balances.
4. The ordered boundary argument in II.1 must add the circulation errors without ever multiplying the leading term. This is the part of the proof that would fail if the intervals were paired independently within spatial patches.

The separate quantitative power-law addendum from the first draft is not needed for either question and is outside the claim of this audit.
