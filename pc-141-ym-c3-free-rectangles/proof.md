# Free Wilson rectangles, a static force and a finite test for the 4D SU(3) area law

**[PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) · [YM-C3](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C3/) · Partial result**

Work at unit lattice spacing with pure isotropic defining SU(3) Wilson density proportional to $\exp(b\sum_p\operatorname{ReTr}U_p)$ against probability Haar. Equivalently $\beta_W=3b$. Sum over unoriented unit squares once. A rectangle in a coordinate plane of lengths R,T has observable $W(R,T)=\operatorname{ReTr}U_{R,T}/3$. A free limit is a local weak subsequential limit along rectangular boxes with all faces receding, without boundary fields. Constants C,c below are absolute, may change from line to line, and are not proposed as practical numerical thresholds.

Let $G$ be the Green function of the positive nearest-neighbor graph Laplacian on $\mathbb Z^3$ (no division by 6), and $a_R=(8/3)(G(0)-G(R e_1))$.

## I. Uniform estimate with no finite-test hypothesis

For any Wilson Gibbs state, in particular every free limit, and $T\ge R\ge1$, $b\ge1$,
$$
 |\mu W(R,T)|\le
 \exp\left\{\frac{-T a_R-R a_T+C(T+R)(T^{-1/8}+b^{-1/32})}{b}\right\}.
$$
For the other orientation interchange R and T. This is a leading perimeter estimate with a separation-dependent coefficient.

The proof starts from a four-dimensional extension with prescribed surface links in [part 1](1-fill.md). The two-dimensional intersections of the faces require their own energy term. Choosing all eight face positions independently in [part 2](2-energy.md) gives a conditional exponential moment at scale $1+R^4/b$ for the energy inside a radius R box. [Part 3](3-upper.md) combines it with a conditional Dirichlet network estimate and collects the errors along the four sides.

## II. Matching rates and force for an ordered class of free limits

First take the infinite-time limit of free boxes at fixed spatial section, then any spatial exhaustion subsequence giving a local limit. T now always measures time. Write $k=\lfloor b^{1/32}\rfloor$. In every such limit, at sufficiently large b, uniformly for $1\le R\le k/2$ and all $T\ge1$,
$$
 \mu W(R,T)\ge(1-C/k)\exp[-(a_R+C/k)T/b].
$$
Thus $V_b(R)=\lim_{T\to\infty}-T^{-1}\log\mu W(R,T)$ exists on this range,
$$
 |bV_b(R)-a_R|\le C/k,\qquad
 4\pi b R^2 (V_b(R+1)-V_b(R))\to 8/3
 \quad (R\to\infty,\ R=o(b^{1/64})).
$$
Moreover, for $R\log(2+R)\le c b^{1/4}$ we get $c'\le bV_b(R)\le C$ with no sharp coefficient asserted on this larger range. In particular if any estimate $|\mu W|\le C(b)e^{-d(b)RT}$ holds in all free limits, then $d(b)\le C\log(b)/b^{5/4}$ for all large b where it holds.

[Part 4](4-static.md) converts a variational estimate into a multiplicative lower bound for the straight line by a spectral cutoff. A second family of paths controls link usage and the area needed to return to that line. Only time stationarity is used here. The current and derivative methods build on [Kim 6377](https://github.com/OpenRSI-Foundation/physics-commons/issues/6377) for periodic Polyakov pairs. The smaller force window here concerns ordinary contractible rectangles in a different class of states.

## III. Conditional area law and a necessary size for the test

For a section of three sides $2s$ with free (F) or periodic (P) boundaries, let $Z_A(t)$ denote the partition function extending it in direction four by t edges with type A. Assume for some integer $s\ge3$ and $0<\rho\le1/100$,
$$
 \frac{Z_F(s) Z_P(s)}{Z_F(2s)}\le 1+\rho
 \quad\text{on all of FFF, FFP, FPP, PPP}.
$$
Put $q=80\rho$. Then in every free limit for all positive R,T,
$$
 0\le\mu W(R,T)\le\exp[-RT\log(1/(16q^{16}))/(1024s^2)].
$$
At sufficiently large b any such s must satisfy
$s\ge c b\sqrt{\log(1/(16q^{16}))}\ge c' b$.

[Part 5](5-flux.md) gives the proof independently of the sharp force calculation. The sufficiency argument propagates the two nontrivial center sectors together on tori with two large transverse directions. It accounts for both height errors, the cost of widening and the return to all free limits. For necessity it uses the resulting identification with periodic cube limits and rederives the small-square estimate from [6476](https://github.com/OpenRSI-Foundation/physics-commons/issues/6476).

## Unresolved

Part I saturates at a perimeter exponent when b is fixed. Part II controls growing windows as b increases. Part III has an unproved hypothesis in the requested regime. No proof that the four tests pass for all sufficiently large b, no unconditional area law, continuum force or continuum mass gap is claimed. See [audit](audit.md) for comparisons and limitations.
