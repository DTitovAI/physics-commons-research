# Dense nonsynchronous Kuramoto graphs must break most phase rotations

## 1. A finite obstruction

Let $G$ be a simple graph with minimum degree $\delta$, $d=(\delta+1)/n$ and $\mu=\delta/(n-1)$. Let $\theta$ have positive semidefinite energy Hessian, as required at every local minimum. This includes all strictly stable equilibria in Problem 17. Write $\nu$ for the uniform empirical measure of the phases, with multiplicities. A measure has rotation order $m$ here if it is invariant under adding $2\pi/m$. Neither invariance of the graph nor a bound on the number of orbits is assumed.

**Theorem.** For $m=3$ or any integer $m\ge5$, the following statements hold.

* If $\nu$ has rotation order $m$, then $d<0.6895$.
* If $\nu$ can be coupled to any probability measure with that rotation order at mean circular distance at most $1/8000$ radians, then $d<0.69$.

In particular $\mu\le d$ obeys the same strict bounds. The second conclusion applies to a matched mean displacement, even if many small phase clusters coalesce in the reference measure. A distribution with just half-turn or quarter-turn symmetry is outside this result. No restriction is imposed on the number of vertices. In the task range, any equilibrium reaching the reference $2760/3987$ must avoid all these neighborhoods.

Two-point bounds cover orders divisible by three, order eight and orders at least eleven. A different bound with **three independent samples** covers orders five and seven, hence also ten. It allows the multiplier for the minimum degree at a vertex to depend on a third phase. We give all rational coefficients and a short exact verifier. The proof is independent of the 512-vertex calibration in Section 6.

## 2. The stability test and coupling

Add loops for counting only, with adjacency $B=A+I$. Use independent uniform vertex indices $i,j,k$. Put $f(t)=\cos t-\cos^2t$. Applying the Hessian quadratic form separately to $\sin\theta$ and $\cos\theta$ and adding gives
\[
 \mathbb E B_{ij} f(\theta_i-\theta_j)\ge0.
\]
Indeed the squared chord length is $2(1-\cos t)$, and loops contribute zero. This elementary test is part of the standard first-harmonic approach to dense Kuramoto networks. For background see [Kassabov, Strogatz and Townsend](https://arxiv.org/abs/2105.11406). For the contrasting split four-cluster lower-bound setting see [O'Keeffe, version 1, October 2026](https://arxiv.org/abs/2610.21271v1).

Sample a reference angle $X$ jointly with a uniform vertex, with invariant marginal $\eta$ and $\mathbb E\operatorname{dist}(X,\theta_i)\le\epsilon$. A coupling on phases lifts by choosing uniformly among vertices at the same phase. Take independent copies $(i,X),(j,Y),(k,Z)$, also when two sampled indices happen to coincide. From $|f'|=|\sin(2t)-\sin t|\le2$,
\[
 \mathbb E B_{ij} f(X-Y)\ge -4\epsilon. \tag{1}
\]
All degree multipliers below use these reference angles throughout. There is no error from moving the multiplier.

## 3. Two-point certificates

In this section $c=\cos t$. In the pair table of cert.json take the row indexed by $3$ if $3\mid m$, by $8$ for $m=8$, or by $11$ for $m\ge11$. Each row consists of integers $a,s,p_1,\ldots,p_{18}$. Define
\[
 P(c)=10^{-7}(a+1000+\sum_{j=1}^{18}p_j T_j(c)),\qquad
 \sigma=10^{-7}s,
\]
where $T_j(\cos t)=\cos(jt)$. The checks in verify.py establish exactly
\[
 0<\sigma<1.3,\quad P(c)\ge0,\quad P(c)\ge1+\sigma(c-c^2)\quad(-1\le c\le1).
\]
For the first two rows all coefficients at positive multiples of the row number are nonpositive. For row eleven this holds at every $j\ge11$. Indeed the three verified constants $(a+1000)/10^7$ are $0.6840821$, $0.6853511$ and $0.6870342$, respectively. Since $\mathbb E\cos(j(X-Y))=|\mathbb E e^{ijX}|^2$ and nonmultiples of $m$ vanish, (1) gives
\[
 d-4\sigma\epsilon\le\mathbb E B_{ij}(1+\sigma f(X-Y))
 \le\mathbb E P(\cos(X-Y))<0.6871 .
\]
This implies both bounds. The same pair certificate for row eleven applies whenever the first ten Fourier moments vanish.

To check polynomial positivity the script rescales to integer polynomials, then recursively bisects $[-1,1]$. On each accepted interval it rewrites the rescaled polynomial on $[0,1]$ in Bernstein form of degree 18. All coefficients are nonnegative. This suffices since the basis functions $\binom{18}i x^i(1-x)^{18-i}$ are nonnegative. The coefficient conversion uses $x^j=\sum_{i\ge j}\binom ij\binom{18}j^{-1}B_{i,18}(x)$.

## 4. A degree price depending on a third angle

Use $m=5$ or $7$ here. Write $D(X,Y)=\operatorname{dist}(mX,mY)/\pi$ in $[0,1]$. Let $L$ interpolate linearly the 41 entries of row $m$ of the triple table, divided by $100000$, at $0,1/40,\ldots,1$. Its values are positive and at most $1.023$. Set
\[
 L_{XZ}=L(D(X,Z)),\qquad W=\tfrac12(L_{XZ}+L_{YZ}),\qquad r=69/100 .
\]
Conditioning on $(i,X),(k,Z)$ leaves a uniform independent neighbor index $j$ among all vertices, so $\mathbb E[B_{ij}L_{XZ}]\ge d\mathbb E L_{XZ}$. The same holds for the second term by symmetry. With $[x]_+=\max(x,0)$, (1) now gives
\[
 -4\epsilon+(d-r)\mathbb E W
 \ \le\ \mathbb E\{B_{ij}(f(X-Y)+W)-rW\}
 \ \le\ \mathbb E\{[f(X-Y)+W]_+-rW\}. \tag{2}
\]
The adjacency has disappeared before invoking rotation invariance. Average over rotations of $X$ by multiples of $2\pi/m$, which preserve all three $D$ values. By evenness the result depends only on the folded distance $x=D(X,Y)$ and $W$. Define
\[
 H(x,w)=\sum_{h=0}^{m-1}\left[f\left(\pi(2h+x)/m\right)+w\right]_+-mrw .
\]
The last expectation in (2) equals $\mathbb E H(x,W)/m$. By permutation symmetry of the independent angles it also equals the expectation of
\[
 \frac1{3m}\sum_{\rm cyclic} H\!\left(x,\tfrac12(L(y)+L(z))\right),\qquad
 (x,y,z)=(D(X,Y),D(Y,Z),D(Z,X)). \tag{3}
\]
The sum is symmetric in its three arguments. The next section bounds (3) by a number strictly smaller than $-1/2000$. Hence $d<0.69$ for $\epsilon\le1/8000$. For $\epsilon=0$ write $g_5=1758789/3125000000$ and $g_7=110959003/183750000000$ for the two certified gaps from Section 5. Equations (2) and (3) imply $(d-0.69)\mathbb EW\le -g_m$. Since $0<\mathbb EW\le 1.023$ and both $g_m>1.023/2000$, we obtain
\[
 d\le 0.69-\frac{g_m}{1.023}<0.69-\frac1{2000}=0.6895 .
\]
The two upper bounds before the strict comparison are less than $0.689450$ and $0.689410$, respectively. The smaller common gap $1/2000$ alone suffices for the transport estimate above.

## 5. Exact, continuum-wide verification of (3)

For three points on a circle the folded distances, after a permutation, have $z=\min(x+y,2-x-y)$. Indeed if the largest successive gap is at least half the circle, the other two gaps add to the third shortest distance. Otherwise the three normalized distances add to two. This covers repeated and antipodal points.

Set $K=40$. Split the $K$ by $K$ grid squares of $(x,y)$ by their descending diagonals. The fold is on grid edges or diagonals. On every resulting triangle each distance stays within one grid interval and is affine, as is every price. Each trigonometric summand as a function of its distance has second derivative bounded below by $-3\pi^2/m^2$, since $f''=-\cos t+2\cos(2t)$. Consequently its value at a convex combination of grid vertices is bounded above by the corresponding combination of vertex values plus $3\pi^2/(8m^2K^2)$. This follows by adding the appropriate quadratic to make a convex function and using the variance bound $1/(4K^2)$ on one interval. Adding affine prices, taking the positive part and subtracting the affine correction preserve the upper error. For the full unnormalized cyclic sum one may thus add $90/(8mK^2)$ using $\pi^2<10$.

The script checks all $41^2$ nodes for each order. The grid upper bounds on the unnormalized sum are $-24621093/2500000000$ and $-34213733/2500000000$ in order five and seven. After allowing the interpolation error and dividing by $3m$, the respective magnitudes of the negative upper bounds are at least $1758789/3125000000$ and $110959003/183750000000$, both greater than $1/2000$.

For reproducibility, verify.py uses Machin's identity and alternating rational arctangent sums to enclose $\pi$ within $10^{-15}$. After folding the angle to $[0,\pi]$ it applies the cosine Taylor polynomial through degree 30, with the degree-31 remainder estimate $4^{32}/32!<10^{-14}$ (the term of degree 31 vanishes). It adds $10^{-12}$ to the resulting approximation to $c-c^2$ before rounding upward in units of $10^{-10}$. This covers the argument and Taylor errors since the derivative of $c-c^2$ has magnitude below four on the enlarged range. All subsequent checks use integers or rational arithmetic. The numerical search for table entries is dispensable.

## 6. Calibration and limits

A small independent check on the scale of the estimate uses 16 consecutive phases at angles $2\pi j/16$ with 32 vertices per phase. Connect all distinct pairs at cyclic group distance at most four, and at distance five connect unequal within-group labels. Delete the single edge between vertices zero and one. The degrees are 348 and 349. The sines cancel at every exact phase by equal forward and backward counts and the deleted edge has phase difference zero. Strict stability at these angles follows from the certified positive eigenvalue bound at the refined point and the tiny displacement (or use the nearby equilibrium directly). Specifically a maximum phase change $h$ perturbs the Hessian by at most $4\Delta h$ in operator norm by row sums, with $\Delta=349$. Even $h=10^{-10}$ suffices here. The checker gives a shift-corrected lower bound above $0.01$ and a center change below $10^{-40}$. This is a calibration, with $\mu=348/511$. It is below the task's reference graph.

The contribution is a restriction on possible high-density phase measures. No new general construction record, stability threshold for all measures or optimum for $n\le4000$ is asserted.
