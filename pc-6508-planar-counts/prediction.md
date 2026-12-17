# How much count uncertainty can survive at many scales?

Denis Titov (Independent researcher) · PC-6508

Let $B_R$ be the disk of radius $R$ at zero, $N_R$ its count and $\mathcal E_R$ the entire exterior counting measure. Define
$$
 e_p(R)=\inf_{h}\|N_R-h(\mathcal E_R)\|_{L^p},\qquad p=1,2,
$$
over arbitrary measurable real predictors. The squared second error, when the count is square integrable, is the mean conditional variance. Write $R_k=2^k$ for $k\ge0$.

**Theorem 2 (attainable lower envelopes).** In the class of stationary simple unit-intensity planar processes with a jointly stationary square-integrable lattice matching,
$$
             \sum_{k\ge0} (e_1(R_k)/R_k)^2 <\infty .                      \tag{1}
$$
The same holds for $e_2$ if the number of points in every unit ball is bounded by one deterministic constant. Both bounds admit explicit affine predictors from a surrounding annulus. Conversely, for **every** nonnegative square-summable sequence $a_k$, there is a single process in the latter class, with deterministic separation and covering radii and a matching with all finite moments, such that
$$
                e_2(R_k)\ge e_1(R_k)\ge c\,a_k R_k                      \tag{2}
$$
for all sufficiently large $k$, with $c>0$ allowed to depend on the sequence. It can be ergodic, or alternatively isotropic. Thus the allowable sequences of simultaneous lower bounds up to constants are characterized. We do not claim an asymptotic equivalent for each individual error. For example, $a_k=(k+1)^{-1/2-\epsilon}$ works for each $\epsilon>0$, whereas $(k+1)^{-1/2}$ cannot be a lower bound for all large $k$.

This concerns *prediction* even by nonlinear rules. Unconditional number-variance summability for unrestricted square-integrable perturbations would be false. See the discussion after Theorem 4.7 in [Lachièze-Rey](https://arxiv.org/abs/2510.18392).

## 1. The annular estimator

Convolve the process with a smooth probability bump $\rho$ in the disk of radius $1/4$, obtaining the density $p$. Couple Lebesgue measure $dx$ to $p(y)dy$ by sending each unit square of the shifted reference lattice to the bump at its matched point, independently of position within that square. Write the stationary coupling as $Q(dx,dy)=dx\,Q_x(dy)$. The expected squared length per unit area is some $M<\infty$.

Choose smooth real $\phi$ equal to one on the disk of radius two, zero outside the disk of radius three. Set
$$
 g_k(x)=R_k^{-1}\phi(x/R_k),\qquad Y_k(z)=\int g_k(y-z)(p(y)-1)\,dy.
$$
Then $R_kY_k(0)$ is $N_{R_k}$ minus an affine predictor. Its exterior weights are determined by $\check\rho*\phi(\cdot/R_k)$, equal to one throughout the disk and supported within radius $4R_k$ (here the scaling applies to $\phi$ before convolution). The predictor subtracts the exterior weighted count from the deterministic integral of the weight.

We use a basic square-function estimate. With $h=\nabla\phi$ and $h_k(x)=R_k^{-2}h(x/R_k)$, the convolution analysis and synthesis operators satisfy
$$
 \sum_k\mathbb E|(h_k*D)(0)|^2\le C\mathbb E|D(0)|^2,\qquad
 \mathbb E|\textstyle\sum_k(h_k*Z_k)(0)|^2
 \le C\sum_k\mathbb E|Z_k(0)|^2.                                      \tag{3}
$$
Here $D$ and the $Z_k$ are stationary square-integrable fields, jointly stationary for the second estimate. Reflections, components and dot products only change constants. Indeed $\widehat h(0)=0$ and $|\widehat h(\xi)|\le C\min(|\xi|,1/|\xi|)$ by smoothness and compact support. Hence $\sup_\xi\sum_k|\widehat h(R_k\xi)|^2<\infty$. Plancherel and Cauchy–Schwarz prove the deterministic spatial inequalities. For any finite list truncate inputs to a large box enlarged by the maximum kernel radius, average on the original box, take expectations and let the box grow. This proves (3), with constants independent of list length.

## 2. Arbitrary square-integrable matching

Set $D(x)=\int (y-x)Q_x(dy)$, so $\mathbb E|D(0)|^2\le M$ in a stationary version. Taylor expansion in the coupling gives
$$
 Y_k(0)=\int h_k(x)\cdot D(x)\,dx+T_k,\qquad
 \mathbb E|T_k|\le (M/2)\|\nabla^2 g_k\|_{L^1}\le C M/R_k .
$$
Indeed the expectation measure of $(x,y-x)$ equals Lebesgue measure times the typical displacement law by translation invariance. At any interpolation fraction the integral of the translated Hessian norm is unchanged. This argument does not require a bound on the density $p$. Summing squares of the first absolute moments now gives (1) by (3).

## 3. A mean-square version under bounded local counts

Here $p\le C_0$ deterministically and $Y_k$ is bounded for each fixed $k$. For a finite set of scales form the stationary smooth function
$$
 f(y)=\sum_k\int g_k(y-z)Y_k(z)\,dz,\qquad A=\sum_k\mathbb E Y_k(0)^2.
$$
Stationarity and Fubini give
$$
 A=\mathbb E[f(0)(p(0)-1)]
   =\mathbb E\int_{x\in[0,1)^2} (f(y)-f(x))Q(dx,dy).
$$
For the second equality one can sum over unit source and target cells and translate by their offsets. This exchange holds also for nonnegative stationary marks by Tonelli. By (3), $\mathbb E|\nabla f(0)|^2\le C A$.

Use the centered disk maximal average $\mathcal M$ and the elementary inequality
$$
 |f(y)-f(x)|\le C|x-y|\left(\mathcal M|\nabla f|(x)+\mathcal M|\nabla f|(y)\right).
$$
Indeed compare each value to its average over the disk with radius $|x-y|$ by telescoping the half-radius averages using the ball Poincaré inequality. Compare the two large averages inside the disk of twice the radius centered at $x$ by the same inequality. The maximal operator has a stationary $L^2$ bound by the box argument of (3) for radii at most $r$, followed by monotone convergence in $r$. For the spatial bound, the disjoint-ball covering argument gives measure at most $C\|u\|_1/t$ for $\{\mathcal M|u|>t\}$ (cover compact subsets by finitely many witnessing balls and greedily retain largest disjoint balls, tripling to cover). Apply this to $u1_{\{|u|>t/2\}}$ at threshold $t/2$ and integrate against $2t\,dt$ to get the $L^2$ bound.

Cauchy–Schwarz in the coupling, followed by the two marginal identities and $p\le C_0$, yields
$$
           A\le C\sqrt{M}\sqrt{(1+C_0) A}.
$$
This uniform inequality proves the second assertion. The special case of bounded displacements also admits the direct Taylor proof since its remainder is deterministically $O(1/R_k)$.

## 4. One law with prescribed uncertainty at all large scales

Use the auxiliary construction in [Theorem 1](construction.md) with altered coefficients. Normalize $a$ by $\max(1,\sup_k a_k)$, absorbing the change in $c$. Define
$$
 b_0=1,\qquad b_n=\max(a_{n+6},2^{-1/2}b_{n-1})\quad (n\ge1).
$$
Then $2^{-n/2}\le b_n\le1$, and $\sum b_n^2\le 2(1+\sum a_k^2)$. At a fixed edge the level terms are independent and centered conditional on the grid, with absolute bounds $2b_n$. Consequently their sum converges almost surely and in $L^2$ by the square-integrable martingale convergence theorem. All edge coordinates have subgaussian tails by multiplying the bounds $\mathbb E e^{tX_n}\le\cosh(2tb_n)\le e^{2t^2b_n^2}$, using the chord bound for the exponential on the indicated interval. There are only countably many edges. The directional differences converge absolutely, with $H\le4$. Section 2 of Theorem 1 applies. Its target-cell cost argument with higher powers proves all finite moments. The ergodicity proof is unchanged.

Take a square $B_n$ of side $s=2^n$ containing the auxiliary origin. Every physical cell in it lies within $B_{64s}$ after the shift, since each coordinate has absolute value at most $32(s+1)$ and $s\ge4$ suffices. Put $m=\lfloor s b_n/8\rfloor$. Add $m/(2^j b_j)$ modulo two to each ancestral mark at level $j\ge n$. The chance of a wrap somewhere is at most
$$
          \frac{m}{2 s b_n}\sum_{\ell\ge0}2^{-\ell/2}<1/4 .
$$
With no wrap the divergence change is $m1_{B_n}/s^2$. This is generally fractional at each site. Simply reusing all correction variables could reveal it outside the square.

Instead, on that event choose a circle flow $q$ supported on edges **internal** to $B_n$ with divergence $-m1_{B_n}/s^2$ modulo one. Its total requested divergence vanishes on the circle. A fixed spanning tree works by solving at leaves and sending the remainder to the root. Set $\eta'=\eta+q$ modulo one. Conditional on all marks this is exactly the required law by Section 2. In the wrap case sample the new correction by the original recipe. Thus both marginals are unchanged. The real representative difference $\eta'-\eta$ on the no-wrap event still has internal support and its real divergence sums to zero on the square. Consequently *all* outside cell counts agree and the total inside differs by $m$. Use identical slot jitters. Even after the second rounding only labels can have changed elsewhere.

For every predictor, on this event its two errors have absolute sum at least $m$. Taking expectations gives $2 e_1(64s)\ge3m/4$. For all large $n$, $m\ge s b_n/16$ by $s b_n\ge 2^{n/2}$. This proves (2) at every large dyadic radius, with the shift by six already included in the choice of $b_n$. The same holds for the [rotation mixture](rotations.md). The examples have bounded local counts. For summable $a_k$ the recursion also gives $\sum b_n<\infty$, hence a deterministic displacement cap by the interval rule.

The lower-bound construction uses a single process. Couplings may depend on the observed radius, just as the predictor may. Nothing requires an observer to use a linear or continuous statistic.
