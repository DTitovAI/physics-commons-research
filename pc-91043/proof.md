# Upper contact clusters of an optimal friction pad

Denis Titov · [PC-91043](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91043) · [problem proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9335)

## Result

This is a partial answer. We give a structural theorem about the obstruction left by [Yohtaro Soga, #10606](https://github.com/OpenRSI-Foundation/physics-commons/issues/10606). His conditional theorem gives load identification if the positive dual support away from the origin is finite. Here we treat the possibly infinite support itself. The theorem below refers to a fixed supporting measure of the type used there and to **any** limiting load for the problem. Coordinates are inverted, so a radius $c$ in this note corresponds to a physical radius fraction $1/c$.

Let $C$ be the set of positive accumulation radii of $\operatorname{supp}\beta^+$, with $\beta$ the supporting measure. Then

1. $C$ is a finite union of disjoint compact intervals, allowing singletons, strictly inside $(1,b)$, where $b$ is the terminal radius of #10606.
2. In each nondegenerate interval the primal discrepancy is identically at its upper bound, and the dual potential is identically zero. The planar load has **strictly positive analytic density** in the interior.
3. At every $c\in C$ the rescaled planar load has a unique constant-density tangent in the normalization below. Among points of $C$ its density vanishes **exactly** at the endpoints, counting singletons as endpoints. The endpoints and the zero-density condition are common to all limiting loads for this dual.

Consequently a negative answer requires at least one such zero-density radius. For instance, it would suffice for an affirmative answer to exhibit one limit with strictly positive lower annular density at every accumulation radius of its own support in $(1,b)$. This criterion involves the primal load alone once the terminal radius is fixed. We do not establish it in general. A hole in the load away from its support does not count as a vanishing lower density in this test.

## 1. Inputs and notation

We use [Zhang and Cui, §§3–8](https://github.com/DelicateNorman/friction-pad-edge/blob/7b9860ca0962acc204b3d27f7a70f296323f3eb9/proof.pdf) and the following fixed version of Soga's supplements: [compact saturation](https://github.com/gawakkyu0603-bit/physics/blob/5539df5417acefb7dc1f9ba365c5f66ce77fe2fe/OpenRSI-Physics/physics-commons-pc91043/solution.md), [negative contacts](https://github.com/gawakkyu0603-bit/physics/blob/5539df5417acefb7dc1f9ba365c5f66ce77fe2fe/OpenRSI-Physics/physics-commons-pc91043/contacts.md), [conditional theorem](https://github.com/gawakkyu0603-bit/physics/blob/5539df5417acefb7dc1f9ba365c5f66ce77fe2fe/OpenRSI-Physics/physics-commons-pc91043/conditional.md). The [moving-annulus result of Yue Ma, #12472](https://github.com/OpenRSI-Foundation/physics-commons/issues/12472) concerns extraction of moments on changing measurement scales. Here the limiting measure is already taken.

Write $L=(-\Delta)^{3/2}$, $\Lambda=(-\Delta)^{1/2}$ on the plane and $k_*=9/(2\pi)$. For separated supports use the positive off-diagonal kernel
$$
 I_E f(X)=k_*\int_{|Y|\in E} f(Y)|X-Y|^{-5}\,dY.
$$
It is radial for radial inputs. All measures below are planar lifts. The inverted measure $\mu$ is a vague limit of the images of $R^3(r/R)dP_R$ on $r>0$ by $r\mapsto R/r$. The sought observable tends along that subsequence to $\int y\psi(1/y)\,d\mu(y)$ in radial notation.

Use $w=K+D$, $u=-\phi$ as in #10606 and put $V=2K-w$. The needed inputs are
$$
 0\le V,w\le2K,\quad w(0)=K,\qquad LV=3\,dX-2\pi\mu,\quad Lu=2\pi\beta .
$$
Here $K>0$, $\mu\ge0$, $u<0$ inside the unit circle and $u\ge0$ outside. On $r>1$, $\mu$ is supported on $\{u=0\}$, $\beta^+$ on $\{V=0\}$ and $\beta^-$ on $\{w=0\}$. The functions $w,u$ vanish beyond $b$ and are $C^{1,\alpha}$ on compact positive-radius annuli for $\alpha<1$. By the exclusions at 0, 1 and $b$ in the conditional theorem, $C$ is compactly contained in $(1,b)$. Where the load is absent,
$$
 \Delta^2 V(X)=\int |X-Y|^{-3}\,d\mu(Y)>0. \tag{1}
$$

## 2. Contact jets and the tangent

At $c\in C$, $V(c)=V'(c)=0$, and $\beta\ge0$ near $c$. This radius is an accumulation of the support of $\mu$. Otherwise on either adjacent punctured interval $(r\partial_r)^2\Delta V>0$ by (1). A strictly convex function of $\log r$ cannot have infinitely many zeros. Successive zeros of $V'$ force zeros of $\Delta V$ by Rolle applied to $rV'$. Thus $u(c)=u'(c)=0$ too, with zeros accumulating there.

We have
$$
 \Delta V(c)=\Delta u(c)=0,\qquad |V(r)|+|u(r)|=o(|r-c|^2). \tag{2}
$$
Here Laplacians use the Coulomb representatives. In fact $\Delta V$ is the Coulomb potential of the finite signed difference $\mu-3\,dX/(2\pi)$ and $-\Delta u$ that of $\beta$. Near $c$ each is a continuous function plus the circular logarithmic potential of a positive measure, by splitting off a neighborhood. As in §2 of the negative contact supplement, the mean with weight $r\,dr$ to each successive zero of the derivative vanishes. Lower semicontinuity gives finiteness at $c$. Means over *all* shrinking intervals with this endpoint converge in absolute mean to the endpoint value. Indeed the angular kernel's mean for a source radius $s$ is bounded by a constant times $1+\log^+(1/|s-c|)$ by integration of the logarithm, and this is integrable by the finite potential. Apply dominated convergence also to the absolute differences. This gives (2) by integrating the radial equation. In particular neither measure has an atom on the circle.

Let $|X|=c$. Then
$$
 T(c)=k_*\int V(Y)|X-Y|^{-5}\,dY\le 3. \tag{3}
$$
To see this take the Poisson semigroup $P_z=e^{-z\Lambda}$ and $J=(1-z\partial_z)P_z V(X)$. As in the negative contact calculation,
$$
 J(z)=\frac{3z^3}{2\pi}\int\frac{V(Y)\,dY}{(|X-Y|^2+z^2)^{5/2}},\quad
 J'(z)/z=P_z\Delta V(X),\quad (J'(z)/z)'=P_z LV(X)\le3 .
$$
The middle expression tends to zero by the absolutely convergent Coulomb formula at $X$, and $J(0)=0$. Integration gives $J(z)\le z^3$. Fatou gives (3). In particular $\int_{|s-c|<\epsilon}V(s)|s-c|^{-4}\,ds<\infty$ by angular integration.

For $\tau\downarrow0$ we have
$$
 \tau^{-2}\mu(X+\tau\,\cdot)\ \longrightarrow\
 \frac{3-T(c)}{2\pi}\,dZ \quad\text{vaguely}. \tag{4}
$$
The notation on the left means a measure of a set $E$ given by $\tau^{-2}\mu(X+\tau E)$. Test $LV$ on $\tau^{-2}\eta((\,\cdot-X)/\tau)$ for smooth compactly supported $\eta$. When $L$ is moved onto this test, its value at $Y\ne X$ tends to $k_*|Y-X|^{-5}\int\eta$ and is bounded by $C_\eta |Y-X|^{-5}$ by scaling and the off-diagonal formula. Use (3) and positivity of $\mu$. In particular the same density is obtained for balls. It also equals
$$
 \lim_{\tau\downarrow0}\frac{\mu\{c-\tau<|Y|<c+\tau\}}{4\pi c\tau}.
$$
Indeed in scaled coordinates with first axis radial, test against a continuous tangential cutoff of integral one and a radial-coordinate test $h$. In polar coordinates the angular average for a circle of radius $c+\tau t$ is $\tau(h(t)+o(1))/(2\pi c)$ locally uniformly for bounded $t$, with a fixed larger compact range sufficient. The local rescaled radial masses are bounded by testing first with cutoffs positive on this range. This gives one-dimensional vague convergence and the interval assertion by approximation.
## 3. The inner sign

We claim that
$$
 I_{(0,c)}u(c)>0,\tag{5}
$$
allowing $+\infty$. The negative part, at radii below 1, is separated. Suppose instead this quantity is nonpositive. For $r>c$ it follows that $I_{(0,c)}u(r)<0$. In fact the ratio of the angular means at $r$ and $c$ of the order-five kernel is strictly decreasing with the source radius $s<c$. The means are $r^{-5}B(s^2/r^2)$ and $c^{-5}B(s^2/c^2)$ where
$$
 B(t)=\sum_{n\ge0}\left((5/2)_n/n!\right)^2t^n.
$$
This follows by binomial expansion. The logarithmic derivative $tB'/B$ is strictly increasing by the variance identity for the normalized series. Compare the ratio at $s=1$ and use the two signs of $u$.

We describe the cut carefully because $w(c)=2K$ does not vanish. For a smooth nonnegative radial cutoff $\chi$ supported outside 1, the commutator identity of §3 of compact saturation gives
$$
 3\int\chi u\le\int u[L,\chi]w,\qquad
 [L,\chi]f=L(\chi f)-\chi Lf. \tag{6}
$$
Cutoffs constant at infinity are allowed. Take $\chi$ increasing from 0 to 1 between $c-\epsilon$ and $c+\epsilon$ with the usual derivative bounds $O(\epsilon^{-j})$. Throughout the strip of double width $[L,\chi]w=O(\epsilon^{-3})$ a.e. To recall the estimate, the commutator formula for $f$ from that section is
$$
 -3\nabla\chi\cdot\nabla\Lambda f+ f L\chi+
 k_*\int\frac{(\chi(X+Z)-\chi(X)-\nabla\chi(X)\cdot Z)
                   (f(X+Z)-f(X))}{|Z|^5}\,dZ . \tag{7}
$$
It uses symmetric truncation. The first derivative of $\Lambda w$ is locally bounded, $L\chi=O(\epsilon^{-3})$ by scaling, and for $|Z|<\epsilon$ subtract the odd cubic in the numerator, using $C^{1,\alpha}$ for $w$. On the rest use boundedness and the linear term. Thus the contribution of the strip in (6) is $o(1)$ by (2). For $r>c+2\epsilon$ the commutator is nonpositive by the off-diagonal formula, so we may discard that contribution. For $r<c-2\epsilon$ it is $L(\chi w)$, bounded by $C|r-c|^{-3}$ by direct integration. The assumed finiteness in (5) gives integrability against $|u|$ even with exponent four in radial distance. Dominated convergence and Fubini yield
$$
 0\le3\int_{r>c} u\le\int_{r>c} w(X) I_{(0,c)}u(X)\,dX<0,
$$
where strictness follows from $w(c)>0$. This proves (5).

## 4. Two nearby cuts

Fix $c_0\in C$. By (5) there is a cutoff radius $d<c_0$, $d>1$, and a neighborhood $N$ of $c_0$ contained in $(d,b)$ in which $I_{(0,d)}u>e>0$. Shrink $N$ so that $\beta\ge0$ there. For any $c_1<c_2$ of $C$ in $N$, put $A=(c_1,c_2)$ and use $A^c$ for the remaining radii. On $A$,
$$
 I_{A^c}u>e,\qquad I_{A^c}V<3. \tag{8}
$$
Indeed the second interaction is strictly convex in $\log r$. Its inside part is a positive sum of powers $r^{-5-2n}$ and its outside part a nonnegative sum of powers $r^{2n}$. The inside part is nonzero by $V(0)=K$. Endpoint values are at most 3 by (3). The power comparison extends to the endpoints by monotone convergence for each side.

For smooth $\chi$ supported in $N$, complementary support gives the exact identity
$$
 0=\int u L(\chi V)=3\int\chi u+\int u[L,\chi]V. \tag{9}
$$
Here the distribution on the left is paired by symmetry with $Lu$, and $u\mu=0$. This uses the same commutator justification as (6), or subtracts the formula for $w$ from the constant case. Pass to the indicator of $A$ by smoothing the two steps. The two strips cost $o(1)$ by (2) and (7). On the part of $A$ away from the strips the commutator is $-I_{(0,\infty)}((1-\chi)V)$, uniformly bounded up to the double strips by the endpoint integrals (3). In detail, at a distance $h>2\epsilon$ from a cut, the sources across that cut have angular kernel bounded by a constant times its value at the cut, and the transition strip on the same side has distance at least $h/2$. On the exterior the commutator is $I_{(0,\infty)}(\chi V)$, bounded by the same reasoning. Dominated convergence, then Fubini, give
$$
 0=\int_{r\in A}\big[(3-I_{A^c}V)u+V I_{A^c}u\big]\,dX.
$$
By (8), $u=V=0$ on $A$. In its interior $Lu=I_{A^c}u>0$, so $A\subset C$, and the load has analytic density $(3-I_{A^c}V)/(2\pi)>0$ there. Thus $C$ is locally an interval or a point. A finite subcover of its compact set by these neighborhoods shows that only finitely many components occur. The same density conclusion holds throughout the interior.

## 5. Strict slack forces an open flat annulus

It remains to exclude positive tangent density at even an isolated point of $C$. This requires more than taking two cuts. Suppose $c\in C$ and $T(c)<3$. Keep the fixed positive contribution $I_{(0,d)}u>e$ on $N$ from §4. Write $B_h(x)$ in this section for the strip of radii $|r-x|<h$, and
$$
 A_x(h)=\int_{B_h(x)}(V+u)\,dX
$$
when the strip is in $N$. The goal is a decay estimate valid also for centers $x$ near $c$ which need not be contacts.

Choose a smooth cutoff $\chi$ equal to 1 on $B_h(x)$, supported in $B_{2h}(x)$, and a smooth cutoff $\zeta$ equal to 1 on $B_{4h}(x)$, supported in $B_{8h}(x)$. Both have fixed scaled profiles between 0 and 1. Decompose $V=W+Z$ with $W=\zeta V$. Suppose, for a fixed $\kappa>0$, that
$$
 LZ\le 3-\kappa\quad\text{on } B_{2h}(x),\qquad
 h^{-4}\int_{B_{8h}(x)} V\,dX\le\eta. \tag{10}
$$
On $B_{4h}(x)$, $LZ\ge0$ by separation in the open strip, hence $LW\le3$ there. We show that on $B_{2h}(x)$
$$
 \|[L,\chi]W\|_\infty\le\omega(\eta),\qquad \omega(\eta)\longrightarrow0. \tag{11}
$$

### Proof of (11)

Rescale all lengths by $h$ and the values of $W$ by $h^{-3}$. The commutator values are unchanged in these units. Write $f$ for the rescaled $W$ and $R=x/h$, taken larger than 20. Then $Lf\le3$ on $|r-R|<4$, and $f$ is supported on $|r-R|\le8$ with $\int |f(r)|\,dr\le C\eta$. The last assertion follows by $r_{\rm original}\ge c/2$ on the original strip for small $h$. In particular every unit ball has $L^1$ mass $O(\eta)$ by bounded length of its intersection with any circle.

Write $v=\Lambda f$. We justify $\|v\|_{W^{1,\infty}(|r-R|<3)}=o(1)$ as $\eta\to0$. In radial distributions $(r v')'\ge-3r$. Thus $r v'$ has a local bounded variation representative. For fixed $0<t<1/2$ average $r v'/R$ on an interval of length $t$ on either side by a translated smooth probability bump $a$. The averages are $O_t(\eta)$ uniformly in $R$. Indeed
$$
 \int (r/R)v'(r)a(r)\,dr=-(2\pi R)^{-1}\int f\,\Lambda\operatorname{div}(a e_r)\,dX.
$$
The multiplier image of the bump is bounded uniformly for fixed $t$ by the symmetric difference formula, and $\|f\|_1\le C R\eta$. Similarly the mean of $v$ with weight $r a/R$ is $O_t(\eta)$. The one-sided derivative bound gives $|v'|\le C t+C_t\eta$ on the smaller strip by averaging to the right for the upper bound and to the left for the lower one. The same estimate holds on a slightly wider strip by reducing $t$. Let $\eta\to0$ and then $t\downarrow0$, and use the mean estimate for $v$. This proves the assertion.

For clarity about regularity, take $P(Y)$ equal to $(2\pi|Y|)^{-1}$ times a smooth cutoff supported in the ball of radius $1/4$, equal to that kernel near zero. Then $\Lambda P=\delta_0+E$ with $E$ smooth, its first two derivatives and itself $O((1+|Y|)^{-3})$. Near zero this follows by subtracting the fundamental solution, and at infinity by the off-diagonal formula. Thus $f=P*v-E*f$. The last convolution is small in $C^2$ by the unit ball bound and summation. In $|r-R|<5/2$ the first is small in $C^{1,1/2}$: differentiate $v$ once weakly and use $\|P(\cdot+y)-P\|_1\le C|y|(1+|\log |y||)$ for small $y$, obtained by splitting at $2|y|$. Formula (7) in scaled coordinates now gives (11). For $|Y|<1/4$ in its integral subtract the odd cubic, and for larger increments sum the unit ball estimates with the integrable tail. The identity holds in distributions and a.e. by smoothing or by the argument for (6). All estimates here are uniform for centers near $c$.
### From smallness to vanishing

On $B_{2h}(x)$, $[L,\chi]Z=-\chi LZ$. Outside this strip $[L,\chi]V=I_{(0,\infty)}(\chi V)$. Its integral against $u$ there is at least $e\int\chi V$, since all negative values of $u$ are included in the fixed inner part and the remaining exterior values are nonnegative. Equations (9)–(11) yield
$$
 \kappa\int\chi u +e\int\chi V\le\omega(\eta)\int_{B_{2h}(x)} u.
$$
In particular we can choose $\eta$ so small that
$$
 A_x(h)\le 2^{-6} A_x(2h). \tag{12}
$$
Take $\kappa=(3-T(c))/4$. At $x=c$, (10) holds at every sufficiently small scale by (3). For the first inequality split the integral away from a fixed small neighborhood of $c$, where it tends uniformly to the corresponding contribution to $T(c)$, and its near remainder. On the latter, for $|r-c|<2h$ and source $|s-c|\ge4h$, the angular kernel is bounded by $C|s-c|^{-4}$. Thus the near remainder can be made arbitrarily small uniformly. The same integrability gives the second inequality. Consequently (12) implies $A_c(t)=O(t^6)$ by dyadic iteration and monotonicity.

Here are details ensuring that (12) persists through **all** smaller scales at nearby centers. Choose a small fixed $s_0$ so that the contribution from $|s-c|<2s_0$ to the order-four radial integral of $V$ is as small as desired. Let $h_0\ll s_0$, $|x-c|\le h_0/4$, and $h_j=2^{-j}h_0$. In estimating $LZ$ on $B_{2h_j}(x)$, the fixed far part $|s-c|\ge s_0$ costs at most $T(c)+\kappa$ for small $h_0$. The part $4h_0\le|s-x|,\ |s-c|<s_0$ costs at most $\kappa$ by the preceding integrability and the choice of $s_0$. For each remaining shell $4h_{i+1}\le|s-x|<4h_i$, $0\le i<j$, the cost is bounded by
$$
 C h_i^{-4} A_x(4h_i)
$$
because $4h_{i+1}\ge4h_j$. The second quantity in (10) is at most $h_j^{-4} A_x(8h_j)$. Initially $A_x(8h_0)\le A_c(9h_0)=O(h_0^6)$. Assuming (12) at all preceding indices gives
$$
 A_x(8h_i)\le C_0 h_0^6\,2^{-6\max(0,i-2)}\qquad (0\le i\le j)
$$
by $8h_i=h_{i-3}$ for $i\ge3$. Thus the shell costs sum to $O(h_0^2)$ independently of $j$ and the smallness test also costs $O(h_0^2)$. Choosing $h_0$ once proves (10) and (12) by induction. Now $A_x(h_j)=O_x(h_j^6)$ at every such center. Continuity and nonnegativity imply $V(x)=u(x)=0$ for all of them. The fixed inner contribution gives $Lu>0$ throughout this open annulus, so it lies in $C$.

## 6. Consequence and remaining question

Sections 2–5 show that a nonempty $C$ has an endpoint with $T(c)=3$ and vanishing load tangent, for every limiting load. This is an accumulation radius of the load itself by §2. The sufficient criterion in the introduction therefore forces $C=\varnothing$, whence finiteness of the positive support off zero by the endpoint exclusions of #10606. Its conditional uniqueness theorem now gives the same limiting value for every test in the problem, by vague compactness and inversion.

The argument does not exclude a zero-density endpoint. At such a point the coefficient $\kappa$ in (12) is lost. Neither a proof of uniqueness across these endpoints nor two distinct realizing limits are supplied.
