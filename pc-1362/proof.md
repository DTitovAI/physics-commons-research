# An exactly tunable continuous relaxation edge in a thermal Ising chain

**Result.** One fixed, finite-state, nearest-neighbour decorated chain admits Gibbs preparations with two different long-time powers for the *same* bulk observable and local reversible bath. For inverse temperatures $1,5/4,3/2$, quenched to $\beta_f=2$, take the infinite-volume limit first. The observable is the spatial mean of the visible nearest-neighbour spin product. Relative to $\beta=3/2$, the $\beta=5/4$ preparation starts farther away and has a smaller amplitude of the same $e^{-16t/13}t^{-3/2}$ tail. The hottest preparation, $\beta=1$, starts farthest away and has tail $e^{-16t/13}t^{-5/2}$ with nonzero coefficient. Its deviation crosses that for $\beta=3/2$ exactly once, between times $5.40321$ and $5.40322$ at unit update rate.

**The same two tail orders hold for the mean energy density of the entire Hamiltonian, including the auxiliary variables.** For this observable the unique hottest-versus-warm crossover occurs later, between $10.08464$ and $10.08465$. All three preparations approach the bath energy from above in the sense that the energy excess is positive at every finite time.

## Fixed Hamiltonian and reversible dynamics

On an even periodic chain place a spin $s_i=\pm1$ at each vertex and an auxiliary label $a_i\in\{1,\ldots,16\}$ on each bond. Alternate bond types $A,B$. Define the positive 16-vector
$$
 v(x)=\tfrac1{16}(1+15x,1-x,\ldots,1-x).
$$
Put $w_{A,+}=v(1/\sqrt{30}),\ w_{A,-}=v(0),\
w_{B,+}=(13/3)v(0),\ w_{B,-}=v(\sqrt{311/405})$. The temperature-independent Hamiltonian is $H=-\sum_i\log w_{e_i,s_i s_{i+1}}(a_i)$. Gibbs weights at inverse temperature $\beta$ are products of the corresponding vector entries raised to $\beta$.

Write $W_{e,\pm}(\beta)=\sum_a w_{e,\pm}(a)^\beta$. The mean of an unconstrained bond sign of type $e$ is $(W_{e,+}-W_{e,-})/(W_{e,+}+W_{e,-})$. Call the means $u,v$, and put $s=(u+v)/2,\ p=uv$. The finite periodic bond-sign distribution is the product distribution conditioned on total sign $+1$. Its conditioning changes any fixed local moment by a correction tending to zero as the chain length grows, since $|u|,|v|<1$. In particular, for the translation-averaged visible two-point function $C_r$ in the thermodynamic limit,
$$
 C_{2j}(0)=p^j,\quad C_{2j+1}(0)=s p^j,\qquad C_0=1 .
$$
At $\beta=1$, the vector sums give $u=0,v=5/8$. At $\beta_f=2$, the identity $\sum_a v(x)_a^2=(1+15x^2)/16$ gives $W_{e,+}/W_{e,-}=3/2$ for both bond types. Thus the target visible correlations are $q^r$ with $q=1/5$.

At each site, a unit-rate Poisson clock resamples $(s_i,a_{i-1},a_i)$ jointly from its conditional Gibbs law at $\beta_f$, holding all other variables fixed. Each such update satisfies detailed balance and the finite chain is irreducible because all weights are positive. Summing the two auxiliary labels in the conditional law gives the homogeneous Ising single-site heat bath with coupling $K=\operatorname{arctanh} q$. Its new-spin conditional mean is $\gamma(s_{i-1}+s_{i+1})/2$, where $\gamma=\tanh(2K)=5/13$. This marginal law is independent of the old auxiliary labels, so the visible dynamics closes for every initial preparation.

## Spectral density after the thermodynamic limit

Apply the visible generator to $s_i s_{i+r}$, then average over $i$. Only updates at the two endpoints can change the product. This gives
$$
 \dot C_r=-2C_r+\gamma(C_{r-1}+C_{r+1}),\quad r\ge1,\qquad C_0=1 .
$$
For adjacent endpoints the repeated spin has square one, giving exactly the boundary term. The infinite chain at each fixed time follows either from the local Poisson graphical construction or the finite-ring equations. In the construction, influence from distance $m$ in fixed time $t$ requires an ordered path of at least $m$ neighbouring updates. A union bound is at most $\sum_{j\ge m}(2t)^j/j!$ per endpoint and vanishes with $m$. This justifies taking the volume limit before the time asymptotic.

For $d_r=C_r-q^r$ the same equation has zero boundary at $r=0$. The initial sequence is exponentially summable. The half-line sine transform diagonalizes the bounded tridiagonal generator. In particular
$$
 d_1(t)=\frac2\pi\int_0^\pi e^{-\lambda(k)t}\sin k\,S(k)\,dk,\quad
 \lambda(k)=2-2\gamma\cos k,\quad S(k)=\sum_{r\ge1} d_r(0)\sin(rk).
$$
The signed spectral density with respect to $d\lambda$ is $S(k)/(\pi\gamma)$ on $[2-2\gamma,2+2\gamma]$. It is the density seen by the specified observable and preparation. We make no spectral-gap claim for unrelated observables of the full decorated chain. Here the positive edge is $\lambda_0=16/13$. Summing the two geometric series gives, for $x=\cos k$,
$$
 S(k)=\sin k\,\left[B_{s,p}(x)-Q(x)\right],\qquad
 B_{s,p}(x)=\frac{s(1+p)+2p x}{(1+p)^2-4p x^2},\qquad
 Q(x)=\frac{q}{1+q^2-2qx}.
$$

Define $M_j=\sum_{r\ge1}r^j d_r(0)$. In particular
$$
 M_1=B_{s,p}(1)-Q(1)=\frac{2p+s(1+p)}{(1-p)^2}-\frac{q}{(1-q)^2}.
$$
As $k$ tends to zero, $S(k)=M_1 k-M_3 k^3/6+O(k^5)$ and $\lambda(k)=\lambda_0+\gamma k^2+O(k^4)$. Thus if $M_1\ne0$,
$$
 d_1(t)\sim \frac{M_1}{2\sqrt{\pi}\gamma^{3/2}} e^{-\lambda_0t}t^{-3/2}.
$$
If $M_1=0,\ M_3\ne0$, then
$$
 d_1(t)\sim \frac{-M_3}{8\sqrt{\pi}\gamma^{5/2}} e^{-\lambda_0t}t^{-5/2}.
$$
For both formulas, away from zero the integral is exponentially smaller. Near zero rescale $k=z/\sqrt t$. The analytic numerator and the bound $1-\cos k\ge 2k^2/\pi^2$ yield an integrable polynomial times a Gaussian. Integrating $z^2$ or $z^4$ yields the constants above. The density itself changes from order $(\lambda-\lambda_0)^{1/2}$ to order $(\lambda-\lambda_0)^{3/2}$ when this first moment cancels.

## Three Gibbs preparations

For $\beta=1$, $d_r(0)=(5/16)\mathbf{1}_{r=1}-q^r$, so $d_1(0)=9/80,\ M_1=0,\ M_3=-75/128$. Here $\sum r^3 q^r=q(1+4q+q^2)/(1-q)^4=115/128$. For the other two preparations the following strict rational enclosures suffice (decimals denote terminating rationals).

| Inverse temperature | $d_1(0)$ | $M_1$ |
|---|---:|---:|
| $5/4$ | $(0.091,0.092)$ | $(0.021,0.022)$ |
| $3/2$ | $(0.062,0.063)$ | $(0.040,0.041)$ |

The script verifies the enclosures with integer square roots and rational interval arithmetic. Raising a positive entry $w$ to $5/4$ uses $w\sqrt{\sqrt w}$, and $w^{3/2}=w\sqrt w$. Thus the three initial observable distances are strictly ordered by temperature. The two generic tails have different positive amplitudes at identical order. The hottest tail divided by either generic one tends to zero as a positive constant times $1/t$. The exponential rate is the same for all three.

## A unique crossover and a certified time

For the hottest state, $B_{s,p}=5/16=q/(1-q)^2$. Hence $B_{s,p}-Q$ is positive for $-1\le x<1$. For $\beta=3/2$, the numerator of $B_{s,p}-Q$, over its positive denominator, is affine in $x$:
$$
 (1+p)[s(1+q^2)-q(1+p)] + 2[p(1+q^2)-qs(1+p)]x .
$$
It is positive at both endpoints, by the exact interval check. The same check holds for $\beta=5/4$. Thus all three observable deviations stay positive for finite times, so crossings of signed deviations are crossings of distances.

For $\beta=3/2$ one has $0.030<p<0.032,\ 0.261<s<0.263$. Its $B_{s,p}$ is strictly increasing on $[-1,1]$. Indeed its derivative has the sign of $(1+p)^2+4p x^2+4s(1+p)x$. The derivative of this last expression is at least $4s(1+p)-8p>0$, and its value at $-1$ is positive by the displayed bounds. The signed spectral weight of the difference between the hottest and this warm state therefore has just one possible change of sign: negative at the lowest rates since $M_{1,\mathrm{warm}}>0$, then positive at higher rates since its integral at $t=0$ is positive. Let $\lambda_*$ denote that sign change. After multiplication by $e^{\lambda_*t}$ the difference of deviations decreases strictly, since its derivative integrates $(\lambda_*-\lambda)$ times this signed weight and a positive exponential. Its original sign changes from positive initially to negative at large time by the two tail formulas. There is exactly one crossover.

For its location let $T$ be half-line nearest-neighbour adjacency with zero boundary. For the initial correlation difference $\delta_r=C_{r,\mathrm{hot}}(0)-C_{r,\mathrm{warm}}(0)$, evaluate $(e^{\gamma tT}\delta)_1$, which has the sign of the actual difference because the omitted factor $e^{-2t}$ is positive. The $j$-th coefficient uses the integer counts of half-line walks of length $j$ from 1. With terms through $m$, the absolute remainder is at most $2e^{2\gamma t}(2\gamma t)^{m+1}/(m+1)!$. The verifier uses $m=48$, outward-rounded dyadic endpoints and $e^z\le 3^{\lceil z\rceil}$. It proves opposite signs at the two rational endpoints $540321/100000$ and $540322/100000$. This certifies a time interval without fitting the late-time data.

## Mean energy of all visible and auxiliary variables

For a bond of type $e$ and sign $z=\pm1$, let
$$
 g_{e,\beta}(z)=-\sum_a w_{e,z}(a)^\beta\log w_{e,z}(a)/W_{e,z}(\beta),
 \qquad g_{e,2}(z)=a_e+b_e z .
$$
Write $\bar b=(b_A+b_B)/2$. Let $E_\beta(t)$ be the full mean energy per bond after the quench and $E_f$ its equilibrium value. The following identity holds for every $t\ge0$:
$$
 E_\beta(t)-E_f=\bar b\,d_{1,\beta}(t)+D_\beta e^{-2t},\qquad
 D_\beta=E_\beta(0)-E_f-\bar b\,d_{1,\beta}(0).
$$
To derive it, condition on the visible trajectory and update times at the two endpoints. After the most recent endpoint update the label has the bath law given the current bond sign, since the visible transitions ignore old labels and one can draw the labels after selecting the new spin. Without either endpoint update its sign is unchanged and its label still has the initial conditional law. This last event has probability $e^{-2t}$ independently of the initial state. Thus the energy expectation on this bond is $\mathbb E[g_{e,2}(z(t))]$ plus a constant times $e^{-2t}$.

The average of $b_e\mathbb E[z_e(t)]$ over the two bond types equals $\bar b C_1(t)+(b_A-b_B)\Delta_{\rm alt}(t)/2$, with $\Delta_{\rm alt}$ half the difference of their sign means. The equation for the bond starting at $i$ has source $\gamma[1+(\mathbb E[s_{i-1}s_{i+1}]+\mathbb E[s_i s_{i+2}])/2]$. The two distance-two terms exchange under a shift by one site in the period-two ensemble. Taking the alternating difference gives $\dot\Delta_{\rm alt}=-2\Delta_{\rm alt}$. Hence all omitted contributions are multiples of $e^{-2t}$, and evaluating at $t=0$ identifies $D_\beta$. The energy uses bounded local functions, so the same thermodynamic limit applies.

For direct computation,
$$
 E_\beta(0)=\tfrac12\sum_{e=A,B}
 \frac{W_{e,+}(\beta)g_{e,\beta}(+)+W_{e,-}(\beta)g_{e,\beta}(-)}
 {W_{e,+}(\beta)+W_{e,-}(\beta)},\qquad E_f=E_2(0).
$$
The rational enclosures from these formulas give $0.1234<\bar b<0.1235$. For the three respective inverse temperatures $D_\beta$ lies in $(0.328,0.330),(0.249,0.251),(0.173,0.175)$. Their initial energy excesses lie in $(0.342,0.343),(0.261,0.262),(0.181,0.182)$. To certify logarithms, reduce each positive entry by a power of two to $1\le y\le2$ and use $\log y=2\sum_{j\ge0}u^{2j+1}/(2j+1)$, $u=(y-1)/(y+1)\le1/3$. After 40 terms the remainder is bounded by $2(1/3)^{81}/[81(1-1/9)]$.

Since $2>16/13$ and $\bar b>0$, the full energy inherits the two distinct asymptotic orders with coefficients multiplied by $\bar b$. Its signed weight is the bond weight scaled by $\bar b$, together with the atom $D_\beta$ at rate $2$. The edge itself remains continuous. All three energy excesses are positive because both terms in the exact identity are positive. For the hottest-minus-warm difference the transient mass is $D_{\beta=1}-D_{\beta=3/2}>0$. The atom lies on the positive side of the unique change of density sign, since at $x=0$ one has $5/16-s/(1+p)>0$ for the warm preparation and $\lambda(\pi/2)=2$. Thus the tilted derivative argument gives a unique energy crossover as well. The same walk enclosure through order $80$, multiplied by $\bar b$ and translated by the difference of transient coefficients, proves opposite signs at $1008464/100000$ and $1008465/100000$.

## Scope and sources

The classical Glauber evolution and the possibility of suppressing a slow mode with a thermal preparation precede this work. The construction here tunes the *continuous* edge in one interacting Hamiltonian and gives both types of acceleration and distinct, certified crossing times for its full energy and a spin correlation. The separate official milestone fixes the exchange energy in a two-dimensional square-lattice antiferromagnet at field $4.01$ and bath temperature $0.067$. That milestone stays open in this work. The estimates refer to expectations of the specified observables, with no claim about distance of the entire distribution to equilibrium. [Physics Commons PC‑1362](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1362)

For the kinetic chain and its correlation equations see Glauber and Godrèche–Luck. Klich and coauthors examine suppression of slow modes and the thermodynamic limit. Teza and coauthors survey the broader literature. Pomares and coauthors investigate an interacting two-dimensional antiferromagnet in the thermodynamic limit. We prescribe a different model and use none of their fitted data. [Glauber](https://doi.org/10.1063/1.1703954) · [Godrèche and Luck](https://arxiv.org/abs/cond-mat/9911348) · [Klich et al.](https://arxiv.org/abs/1711.05829) · [Teza et al.](https://arxiv.org/abs/2502.01758) · [Pomares et al.](https://arxiv.org/abs/2603.11326)
