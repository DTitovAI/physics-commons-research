# A reflected contact opening and a conditional stability test for shifted hard spheres

Denis Titov (DTitovAI) · PC-4462 · partial result

## 1. What can be inferred

The localized-force puzzle concerns **blocking before the opening returns to the original density**. A system jammed to first order under isotropic size changes can have such a return after passing a positive barrier. We study one distinguished opening with every other loaded contact kept. Blocking this path makes no assertion about other paths.

In [Lerner, Düring and Wyart](https://arxiv.org/abs/1302.3990), §§III–V, the third scaling step just before (19) estimates the first new contact by equating a typical far-field displacement to the global minimum gap. The estimated bulk response per unit opening is comparable to the weak force in their localized regime. Counting the weakest forces then also assumes very few unblocked openings. [Wyart](https://arxiv.org/abs/1202.0259) gives the earlier stability argument. [Charbonneau et al.](https://arxiv.org/abs/2011.10899), §§II, IV–VI and Table I, find different statistics for near-FCC and Mari–Kurchan (MK) packings and discuss the short-loop geometry. The small-force law in MK did not by itself explain the discrepancy.

Related contributions study [opening coefficients and localization on PC-1873](https://github.com/TianyuCodings/physics-commons-solutions/blob/7da98b4cec14eca460435e61a295c6ea8e6e974a/PC-001873/README.md) and [buckler-adjacent versus bulk gaps on PC-4463](https://github.com/TianyuCodings/physics-commons-solutions/blob/8520fcae3130881c22b8fa1269143878f3125680/PC-004463/README.md). Here the test follows the signed motion of an individual opened contact up to its nonlinear return.

We isolate the missing joint statistic, give a finite counterexample to inference from the complete lists of scalar gaps and forces, and derive a necessary concentration alternative on a whole window of weak contacts. We do **not** infer which alternative holds asymptotically for the preparation in that study.

## 2. Geometry of the return

Take a cubic three-torus of fixed side $L>2$, with the diameter initially one. Equivalently one inflates spheres at fixed box and shifts. Orient each pair once. Write $r_j$ for its nearest lifted separation including the quenched pair shift. Displacement differences are $\Delta_j u=u_i-u_{i'}$ in that orientation. Other lifts are obtained by adding $L\mathbb Z^3$. Remove rattlers. Pin one translation. Suppose there are $3N-2$ active edges and the square matrix
$$
 A(u,d)_j=r_j\cdot\Delta_j u-d
$$
on them is nonsingular, with $f=-A^{-T}e_{\rm last}>0$. Thus the contact forces sum to one and balance. Here $d$ is half the change in **squared** diameter. In particular $A(u,d)\ge0$ implies $d\le0$, with equality only at the zero vector. This also gives strict local jamming for isotropic size changes by normalizing any hypothesized sequence of feasible displacements with $d\ge0$ tending to zero.

At a four-contact particle $p$ orient the edges outward in the sense $r_j=x_p-x_{i'}+\text{shift}$. Let $w$ be the weak edge, $I$ the three other edges, $S=\sum_{j\in I} f_j$. The three lifted strong-neighbour centres define a plane. Choose its unit normal $e$ so that $\beta=e\cdot r_w>0$. Then
$$
 e\cdot r_j=-a\quad (j\in I),\qquad a=\beta f_w/S>0 .
\tag{1}
$$
The common projection follows by subtracting two vectors, and the value follows from balance. The relevant height involves a local force ratio. It need not scale as the weak force in units of the global mean unless the local support and angle are controlled.

Translate $p$ by $te$ with relative velocities $\chi_j$ (take out a common translation if needed). Set $q=t(2a-t)$. Each strong squared distance is $1-q$ and the weak one is $1+2\beta t+t^2$. At $t=2a$ the particle is reflected in the strong plane. All kept contacts have exactly their old lengths.

**A simple auxiliary path.** With no further motion, choose squared diameter $1-q$, assuming $a<1$. This allows other contacts to open. For an incident lift $r$ its squared slack is $|r|^2-1+2t(r\cdot e+a)$. For all other pairs the initial slack can only increase up to the return. Thus the entire chord is feasible exactly when its reflected endpoint is feasible, with all lifts tested. This auxiliary path can cost more diameter than the contact-preserving opening.

**The contact-preserving path.** Prescribe squared slack $2\beta t+t^2$ for the weak contact and zero for all other active edges. This is a strictly increasing coordinate on the weak opening. Seek the relative separations and diameter as
$$
 r_j+t\chi_j+q\Delta_j u,\qquad \sigma^2=1+2qd .
$$
Write $y=(u,d)$, $b=\mathbf1_I$. Substitution gives the exact fixed-point problem
$$
 y=A^{-1}\left[\frac b2-t E y-\frac q2 B(y)\right],
 \quad (Ey)_j=\chi_j\cdot\Delta_j u,\quad B_j(y)=|\Delta_j u|^2.
\tag{2}
$$
No truncation in $t$ is used. If (2) has a continuous regular branch on $0\le t\le2a$ with $d<0$ and positive $\sigma^2$, its first size return is at $2a$. A regular continuation past the return increases the diameter if no inactive lift interferes. A negative derivative of $q$ and $d<0$ give that sign. The path initially follows the unique release of the weak edge. Regularity and the strict weak-slack coordinate identify the continuation throughout.

Here is a sufficient quantitative test. Let $K=\|A^{-1}\|_{\infty\to\infty}$ in pinned coordinates, $F=S+f_w$. Suppose
$$
 8aK+16a^2K^2<1/2,\qquad
 8aKF+8a^2K^2<S/4,\qquad 2Ka^2<1 .
\tag{3}
$$
Then (2) is a contraction on $\|y\|_\infty\le K$. In this ball every relative correction has norm at most $4K$. The image norm is at most $K(1/2+8aK+8a^2 K^2)$, and the Lipschitz constant is at most the first left-hand side of (3). Regularity holds by the strict bound, including continuation near both endpoints. Multiplying by $f$ gives
$$
 d=-S/2+t f^T E y+q f^T B(y)/2,\qquad -3S/4<d<-S/4.
\tag{4}
$$
For the linear error only the four incident forces enter. Thus the barrier in squared diameter is of order $Sa^2$. At fixed density this has the ordinary localized order in total work when $S$ has order $1/N$. Alternative lifts of active edges cannot interfere if $2a+4Ka^2<L-2$.

## 3. The actual condition and two witnesses with the same scalar data

Follow the unrestricted active solution (2) until its return, even when a spectator would already block it. For each unused lift put
$$
 H_j=(|r_j|^2-1)/2,\qquad
 C_j=\max_{0\le t\le 2a}
 \frac{|r_j|^2-|r_j+t\chi_j+q\Delta_j u(t)|^2+2q d(t)}2 .
$$
The first new equality occurs by return **if and only if** $\max_j C_j/H_j\ge1$. A contact exactly at the endpoint or a grazing contact is counted as a hit. A strict overlap somewhere implies a preceding hit. A strict miss allows continuation to greater density. Only finitely many lifts can matter on a compact path. This criterion depends on signed, opening-conditioned projections, including any local neighbours. It does not pair an unconditional extreme gap with a typical velocity.

Suppose the relative corrections on pairs are bounded by $M_*$ and $d<0$. An initial gap $h_j=|r_j|-1$ on a nonincident pair cannot close if $h_j>M_*a^2$. On an incident pair it cannot close if $h_j>2a+M_*a^2$. These are necessary scale tests for a hit, with both signs of the projected velocity still possible. An inactive incident neighbour strictly overlapping the reflected endpoint necessarily causes a hit by return, unless some other hit occurs first.

**Two exact examples.** The accompanying [rational verification](check.py) constructs seven sites on the torus of side eight. Take $t_0=10^{-7}$, $a=2t_0/(1+t_0^2)$, $b_0=(1-t_0^2)/(1+t_0^2)$. The four active vectors at site 6, to sites 0 through 3, are
$$
 (b_0,0,-a),\quad(-3b_0/5,\pm4b_0/5,-a),\quad(0,0,1).
$$
Their balanced loads are $6,5,5,16a$. Use the complete graph on sites 0 through 5 for the other 15 edges. For its lexicographically ordered pairs use the stereographic unit vector
$(2x,2y,1-x^2-y^2)/(1+x^2+y^2)$ with $(8x,8y)$ successively
$$
 (10,-7),(-10,-2),(-3,-3),(-6,-7),(7,-8),
 (8,3),(-9,-10),(-8,-4),(-3,6),(9,-10),
 (7,-4),(10,7),(3,-3),(4,8),(-2,-10).
$$
Solve the 15 equilibrium equations at sites 1 through 5, then reverse precisely the vectors with negative coefficients and take the absolute loads. The check verifies invertibility, positive loads, $K<34$, $S>1/4$, (3), and the clearance estimates by rational arithmetic. All lifted vectors can be prescribed independently by choosing the shifts, for any initial positions.

The only unused pairs are $6,5$ with vector $(2,0,0)$ and $6,4$ with vector $\pm(1+a)e$, $e=(0,0,1)$. With the plus sign that neighbour remains at distance at least $1+a-4Ka^2>1$. With the minus sign its separation at $t=3a/2$ is at most $1-a/2+4Ka^2<\sqrt{1-2Ka^2}\le\sigma$. All other unused lifts stay clear. Thus the same loaded matrix, the same force list and even the same pair-by-pair gap list admit opposite outcomes. The strict margins and the implicit function theorem also give open sets of shifts with each outcome, without asserting any sampling probability for a particular preparation.

## 4. MK conditioning and a stability alternative

At a fixed active skeleton choose a regular solution using the active shifts only. Assume independent uniform inactive shifts, conditioned just on initial nonoverlap. This specifies a **reference** measure, not the law of a packing selected by a compression algorithm. Suppose other lifts of active edges stay clear. In this reference measure, for each inactive pair let $V_j$ be the torus volume swept out by the balls of radius $\sigma(t)$ centred at $-x_i(t)+x_{i'}(t)$, outside the original unit ball. The centres here are expressed in shift space. Conditional on the skeleton, (2) does not change when we vary the inactive shifts. Therefore the exact reference probability of a miss is
$$
 \prod_j\left(1-\frac{V_j}{L^3-4\pi/3}\right).
\tag{5}
$$
Boundary tangencies have zero volume for this regular family of balls, or equivalently use the union of closed balls for hits. A pair contributes at most the volume of a shell of thickness $2a+M_*a^2$ for an incident pair or $M_*a^2$ otherwise, since $\sigma\le1$. For $L^3\asymp N$ and these thicknesses small, a union bound gives
$$
 {\Pr}_{\rm ref}(\text{hit})\ \le\ C(a+N M_*a^2).
\tag{6}
$$
Here and below constants need not coincide. The bound is independent of whether the opening was selected by the smallest active force or another function of the skeleton. If the prepared conditional law is weighted by a nonnegative integrable selection factor $W$ relative to this reference with positive expectation, the hit probability is instead $\mathbb E_{\rm ref}[W\mathbf1_{\rm hit}]/\mathbb E_{\rm ref} W$. For instance at $a\asymp N^{-1}$ and bounded $M_*$, order-one blocking requires at least order $N$ enhancement of the hit event compared with this reference whenever it has positive probability. One cannot use (5) as the measured gap law of jammed MK states.

**Window theorem for a selected ensemble.** The following test works without independent shifts or a uniform bound on a selection weight. Let $f$ now denote the weak force in mean-force units. Consider contacts in $w/2\le f\le w$, $w=N^{-\alpha}$. Assume

* with probability tending to one their number is at least $c_0 Nw^{1+\theta_\ell}$,
* the expected number of unused pairs with gap at most $h$ is at most $C N h^{1-\gamma}$ at the bulk cutoff used below, with $0<\gamma<1$,
* except for a fraction tending to zero in probability, these openings have regular returns, $a\le C w$, $M_*\le C N^\delta$, and no other active image interferes. Here $\delta\ge0$.

The regular return assumption refers to the active continuation before testing unused pairs. None of these hypotheses follows merely from a fit to a limiting marginal. If
$$
 \frac{1/(1-\gamma)+\delta}{2}<\alpha<\frac1{1+\theta_\ell},
\tag{7}
$$
then with high probability **no** regular candidate in this window can be blocked by a bulk pair. Indeed all such hits need one of the same global gaps below $C' N^\delta w^2$, whose expected count tends to zero. No union over openings is needed. The number of candidates diverges. If only a tight number of openings may miss, all but a vanishing fraction must therefore have an incident spectator within $2a+M_*a^2$, with the required direction to close. If a positive fraction lack these near spectators with high probability, there are at least order $Nw^{1+\theta_\ell}$ misses with high probability.

For $\delta=0$ a nonempty window is exactly $\gamma<(1-\theta_\ell)/2$. Thus recovering the familiar inequality from these hypotheses requires excluding prevalent **local** rescue as well as imposing few misses. With the values in the question, $\theta_\ell=0$, $\gamma=0.413$, take $\alpha=0.90$. There are at least order $N^{0.10}$ candidates under the count assumption and the expected number of potential bulk blockers is $O(N^{-0.0566})$. More generally the window persists for $\delta<2-1/(1-0.413)\simeq0.2964$. Consequently an explanation based solely on losing typical bulk contacts through decorrelation has the wrong effect for this stability test. It makes blocking harder. Measure the conditional incidence of a local hit, the active response bound and the number of genuine misses, together with the force and gap cutoffs.

For near-FCC samples, contacts and neighbours share a common underlying spatial geometry. One cannot independently reverse a single inactive vector as in §3 or use the factorization (5). The pathwise signed test still applies to regular monodisperse four-contact openings, and the counting implication only uses the stated hypotheses. For polydispersity one must use the actual pair contact lengths and size derivative in (2), not substitute unit radii blindly. In particular the near-FCC data in [Table I](https://arxiv.org/abs/2011.10899) do not support inserting a single localized force exponent there. Short-loop suppression in MK and crystalline order near FCC have quite different implications for the conditioning. Neither justifies identifying the closest pair globally with the first closing pair.


## 5. Preparation diagnostic

[probe.py](probe.py) and the [full output](probe.txt) document a finite floating-point test. Each size $32,48,72$ uses 48 seeds ($0$–$47$). In a unit box start with independent uniform pair offsets, and repeatedly maximize the common diameter under tangent nonoverlap inequalities, with a displacement trust region and a periodic overlap check. Retain the positive-load core, refine the square contact equations and take the smallest force on any degree-four site. Rescale by the computed diameter. This is a direct sequential LP model. It does not reproduce the MD–LS plus LP preparation in the source. A degree-four filter also need not identify only asymptotic bucklers.

For reproducibility the following is the sharper sufficient test used by the program. Write $R=Ay$, $R_0=b/2$, $D_j R=\Delta_j u$ with $y=A^{-1}R$. On active edges define
$$
 M_{ji}=|(D_j)_{\cdot i}|,\quad H_{ji}=|\chi_j\cdot (D_j)_{\cdot i}|,\quad
 g_j=|D_jR_0|,\quad h_j=|\chi_j\cdot D_jR_0|.
$$
Here the last two letters designate bounds local to this paragraph. For a vector of positive radii $v$, put $U=g+Mv$. A box about $R_0$ of radii $v$ is invariant and strictly contractive in the corresponding weighted sup norm if, componentwise,
$$
 2a(h+Hv)+a^2 U^2/2<v,\qquad
 2aHv+a^2 U(Mv)<v .
$$
This follows directly from (2), with products componentwise. We also test $f^T v<S/2$, $2Sa^2<1$, and $2a+a^2\max U<L-2$, with numerical margins. The last component of $y$ is $-f^T R$. For inactive pairs the code bounds their relative correction by the central relative correction plus the two sitewise box radii. It declares a return only with sufficient clearance on every unused pair. An endpoint overlap forces a hit. If every nonincident pair has sufficient clearance, the hit must be local.

The test gave the following partition of 144 trials.

| Initial size | Return | Local hit | Hit, first pair unresolved | Regular branch unresolved | Gaps unresolved |
|---|---:|---:|---:|---:|---:|
|32|3|14|6|16|9|
|48|5|7|14|15|7|
|72|8|6|5|19|10|

In particular there were 16 returns and 52 hits, of which 27 were localized by the test. The remaining 76 trials are undecided. The auxiliary chord alone cleared in 49 cases. It must not be substituted for the actual opening. LP solver choices can affect the core. The floating-point inequalities are diagnostics, without directed rounding. Only the seven-site calculation in §3 uses exact arithmetic. The counts do not estimate thermodynamic exponents or establish a particular cause in the published samples. The direct next test is to repeat the opening on those samples, retain unresolved paths and track conditional local hits and growth of the bulk response in successive force windows.

