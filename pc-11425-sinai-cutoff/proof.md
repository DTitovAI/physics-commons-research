# Crossing the positive geometric-pressure cutoff for planar Sinai maps

## 1. Statement

Use the conventions of [Baladi and Demers, here BD, arXiv v3](https://arxiv.org/pdf/2009.10936v3), §§1–2. The table on the flat two-torus has finitely many disjoint strictly dispersing smooth scatterers of positive curvature and finite horizon (no trajectory making only tangential collisions). Work in collision coordinates $(r,\varphi)$, arclength and outgoing angle from the normal, at unit speed. Use the Euclidean unstable Jacobian on the regular set. As in BD, measures charging the singular orbit set have infinite cost for positive $t$.

Write $K=\min\kappa>0$, $\ell=\inf\tau>0$, $x=K\ell$, and

$$
 \Lambda=1+2x,\qquad \rho=1+x+\sqrt{x^2+2x}>\Lambda.
$$

Let $P(t)=\sup_\mu(h_\mu-t\chi_\mu)$, $\chi_\mu=\int\log J^uT\,d\mu$, with the supremum over invariant probabilities. For $b>1$ write $t_b=\sup\{t>0:P(t)>-t\log b\}$. The cutoff in [PC-11425](https://openrsi.foundation/openrsi-physics/commons/p/PC-011425/) is $t_* = t_\Lambda$.

**Theorem.** For every such table,

$$
 1<t_*<\infty,\qquad t_*<t_\rho.
$$

On $(0,t_\rho)$ the pressure is real analytic, the equilibrium probability is unique and exponentially mixing for Hölder observables, and the geometric transfer operator of BD (1.10) has a spectral gap on the BD spaces with parameters tuned on compact parameter intervals as below. In particular the specified endpoint is interior to this regime. There are tables with $t_\rho=\infty$.

This addresses both parts of [Demers and Liverani, Problem 8.3](https://arxiv.org/pdf/2606.10155), with their **specified** constant in (3.6) and operator (3.3). We do not identify the largest interval for arbitrary tables or assert a gap on an arbitrary function space. The example in §5 concerns the **enlarged** interval.

## 2. Keep the transverse displacement

On the BD unstable cone $K\le V=d\varphi/dr\le\kappa_{\max}+1/\ell$, put

$$
 p=\cos\varphi\,|dr|,\qquad w=(\kappa+V)|dr|.
$$

On a smooth branch, primes denoting the next collision,

$$
 p'=p+\tau w,\qquad w'=w+2\kappa' p'/\cos\varphi'.                 \tag{1}
$$

Indeed the change in outgoing direction has magnitude $(\kappa+V)|dr|$. Projecting the endpoint variation of the straight flight perpendicular to the flight removes the variation of flight time. In signed coordinates the derivative, up to the common orientation sign, is

$$
 \frac{1}{\cos\varphi'}
 \begin{pmatrix}
 \cos\varphi+\tau\kappa&\tau\\
 \kappa'(\cos\varphi+\tau\kappa)+\kappa\cos\varphi'&
 \kappa'\tau+\cos\varphi'
 \end{pmatrix}.
$$

The second row follows by differentiating reflection in the turning normal. Thus the image slope is $\kappa'+\cos\varphi'(\kappa+V)/(\cos\varphi+\tau(\kappa+V))$. Time reversal $(r,\varphi)\mapsto(r,-\varphi)$ gives (1) for inverse iteration on the stable cone with $|V|$.

The vector $(p',w')$ dominates the product of $(p,w)$ as a column by

$$
 M=\begin{pmatrix}1&\ell\\2K&1+2K\ell\end{pmatrix}.
$$

Its positive left eigenvector for $\rho$ is $(c,1)$ where $c=2K/(\rho-1)$. In particular $c+2K=\rho c$ and $1+(c+2K)\ell=\rho$. Use the auxiliary norm

$$
 N_x(v)=(\kappa(x)+c\cos\varphi)|dr|+|d\varphi|=w+cp
$$

on the cones (here the subscript denotes the collision point). It is uniformly equivalent to Euclidean length even near grazing. In the expanding direction

$$
 N_{Tx}(DTv)\ge\rho N_x(v),\qquad
 N_{Tx}(DTv)\ge \frac{2K\ell}{1+c/(2K)}\frac{N_x(v)}{\cos\varphi'} .    \tag{2}
$$

The second inequality uses $p'\ge\ell w$, $p\le w/(2K)$. Both estimates hold in reversed time with the arrival angle for that direction. Consequently on **any** cone-stable preimage arc $V_i$ mapped into $W$,

$$
 J_{V_i}^{N} T(z)\le\min\{\rho^{-1},C\cos\varphi(z)\}.              \tag{3}
$$

In particular the extra decay is at the preimage. The constant in front of $\rho^{-1}$ is one.

Iterating (2) gives BD (1.2) with $\rho$ and a fixed prefactor. For an invariant measure of finite cost, integrating the logarithm of the $n$-step estimate and dividing by $n$ gives $\chi_\mu\ge\log\rho$. Equivalently, on the invariant line the norm change is a bounded log coboundary. The original potential is retained.

## 3. Position of the old endpoint

Let $H$ be any finite uniform entropy bound, for instance the log cardinality of a finite generating partition as in BD §1.2. The SRB line gives a finite lower bound and $P(1)=0$ by BD. For $t>0$,

$$
 P(t)\le H-t\log\rho .
$$

Pressure is finite convex, hence continuous there. $P(t)+t\log\Lambda$ decreases at least at rate $\log(\rho/\Lambda)>0$, so there is one zero, at $1<t_*\le H/\log(\rho/\Lambda)$. At that point $P(t_*)+t_*\log\rho=t_*\log(\rho/\Lambda)>0$. The latter function is nonincreasing, which proves the strict interval inclusion. More quantitatively, $P(t)/t=\sup_\mu(h_\mu/t-\chi_\mu)$ yields for $t\ge t_*$

$$
 P(t)/t+\log\rho\ \ge\ \log(\rho/\Lambda)-H(1/t_*-1/t).
$$

Thus the continuation includes every such $t$ for which this right side is positive. No equilibrium at the crossing was assumed.

## 4. Why the spectral conclusion extends

Here are the modifications to the proof of BD, Theorems 1.1, 1.2 and 4.1. Merely improving the integrated exponent would leave their one-step cutting estimate unanswered.

Fix $0<t_0<1<t_1<t_\rho$, enlarging any desired compact interval inside $(0,t_\rho)$ slightly. Choose

$$
 \Lambda<L<\rho,\quad e^{P(t_1)/t_1}>L^{-1},\qquad
 L^{-1}<\theta<\min(L^{-1/2},e^{P(t_1)/t_1}).
$$

Both choices are strict. In the proof use $L$ as hyperbolicity rate and $t_L$ as parameter ceiling. Only the auxiliary norm of §3.1 of BD is changed. No homogeneity set, cone, potential or definition of a strong or weak norm requires replacing Euclidean length by $N$.

**Geometric inputs and pressure.** BD (1.2) holds with $L$. The diameter estimates leading to (2.5) use expansion on cone arcs in each direction. The auxiliary slope estimate following (2.8) also works at this rate. To see this directly, along a fixed smooth orbit of length $j$, the derivative of the projective slope map in its initial slope is

$$
 |\det DT^j|/|dr_j/dr_0|^2\le C\rho^{-2j}.
$$

Indeed $|\det DT^j|=\cos\varphi_0/\cos\varphi_j$ and $|dr_j|\cos\varphi_j\ge\ell w_{j-1}\ge c_0\rho^{j-1}|dr_0|$ with $c_0>0$, by (1)–(2). The reversed estimate follows identically. The one-step slope formula has denominator at least $2\ell K$, so changing the base data costs at most a constant times the changes in the two curvatures, cosines and flight time. Telescoping the slope maps, with the bound above for each following composition, gives the same summable convolution as in BD, using their flight-time Hölder estimate. The old distortion conclusion suffices. For BD's homogeneous pressure $P_*$ one still has $P_*\ge P$ by their Proposition 2.4, before any spectral assertion. For $s>0$ the stable contraction on the invariant line gives

$$
 Q_n(t+s,g)\le C^s L^{-ns}Q_n(t,g)
$$

for the same partition. Thus the slope bound of Proposition 2.6 is at most $-\log L$, including for left slopes. No equality of the two pressures beyond the old cutoff has been used.

**Short pieces.** Take $a=t_0/2$, and a strip exponent $q>2/a$, enlarged if needed. For a sufficiently short cone-stable $W$, the short-arc geometry used in BD Lemma 3.1 is unchanged. There are boundedly many smooth preimage components, all but at most one in the grazing tails when the arc is sufficiently short for the chosen strip cutoff $k_0$. Each component meets each strip in at most one arc by monotonicity. The exceptional component contributes at most one central piece. Estimate (3) gives for the weakly homogeneous pieces

$$
 \sum_i \sup_{V_i}(J^N_{V_i}T)^a
 \le L^{-a}+C_1\sum_{|k|\ge k_0}|k|^{-qa}<\theta^a
$$

by choosing $k_0$ first, then shortening $W$ as in BD (3.2). Multiplication by $L^{-(t-a)}$ gives the bound $\theta^t$ for every $t\ge a$. This proves the replacement of Lemma 3.1.

For the induction over always-short descendants in Lemma 3.3, first iterate in $N$. If $b(z,v)=N_z(v)/|v|$, then along an entire descendant

$$
 J^N T^n=J T^n\, b(T^nz,DT^nv)/b(z,v).
$$

Only **one** bounded conversion is needed on the whole branch before taking its Euclidean supremum. In particular there is no per-collision conversion loss. The remaining Hölder interpolation in that lemma uses the unchanged Euclidean distortion estimate and exponent $(t-\varsigma)/(1-\varsigma)\ge a$. All exponents needed here run over bounded ranges on the chosen compact interval with $\varsigma=0$ or $1/p$ small. The prefactor may depend on that interval.

**Long pieces and interpolation.** In BD §§3.3–3.5 the length comparisons and the lower growth factor $L^{k(1-t)}$ for $t\le1$ use (1.2) on pieces, with its single constant. The competing ratio $\theta^t L^{t-1}$ is strictly below one. Small $C^1$ perturbations of the weight used for uniqueness can still be admitted by these strict inequalities. For the interpolation in §§3.4 and 3.6 put $D(s)=P_*(s)-s\log\theta$. On $[1,t_1]$,

$$
 D(s)\ge D(t_1)\ge P(t_1)-t_1\log\theta>0.
$$

At a starting point $s$ with negative left slope $-\chi$, the left tangent meets the comparison line a distance $D(s)/(\chi+\log\theta)$ to the right. The denominator is positive since $\chi\ge\log L$, and uniformly bounded above by convexity on an interior compact interval. Thus the interpolation steps in BD (3.42) can advance a uniformly positive distance when needed. One can take the next starting point strictly before the intersection, for instance halfway, until the target is passed. In the version using successive overlapping intervals one chooses the starting point sufficiently close to the preceding intersection. The same strict margin holds slightly past $t_1$, so the finite choices in Proposition 3.18 remain possible, including shrinking the perturbation size.

**Gap, equilibrium and analyticity.** In BD §4.1 and (4.6)–(4.7) the three exponential ratios to control are

$$
 L^{-\beta+1/p},\quad L^{-\gamma},\quad
 \theta^{t-1/p}e^{-P_*(t)} .
$$

Here $\beta,\gamma$ are the positive regularity parameters of BD. After fixing strips and $\alpha>\beta>0$, take $p$ large as in their (4.1), then take $\gamma>0$ sufficiently small to meet every upper bound in (4.1), including $\gamma<1/p$. The last ratio is bounded by $\theta^{-1/p}\exp(-D(t_1))<1$ since the slope bound holds down to $t_0$. The geometric comparisons in the strong norms use the same cone expansion. Thus the Lasota–Yorke proof, compact embedding and peripheral-spectrum argument of BD §4 apply with a strict margin. In particular the simple leading eigenvalue is $e^{P_*(t)}$ for

$$
 {\cal L}_t f=(f/|J^sT|^{1-t})\circ T^{-1}.
$$

The estimates on the leading vectors, variational equality and uniqueness in BD §5 use these growth and spectral conclusions and the original finite-horizon hypotheses. The uniform compact-interval margins allow the small perturbations of §5.5 and parameter shifts in §6 (choose the working interval slightly larger first). Polynomial factors times geometric decay there remain summable. Their Corollary 5.3, Proposition 5.7 and analytic perturbation proof in §6 therefore give $P=P_*$, uniqueness, exponential mixing and real analyticity throughout the claimed interval. This argument concerns exactly the stable-Jacobian realization (1.10), with no assertion of bounded similarity via a singular cosine factor.

## 5. An example with the entire positive axis

This also tests sharpness of the two-coordinate estimate. On the unit square torus put round obstacles of radii $0.4,0.2$ at $(0,0),(1/2,1/2)$. They are disjoint and block every straight line transversely. Irrational lines are dense. For primitive rational directions $(m,n)$ other than the axes the spacing of projected lattice lines is $1/\sqrt{m^2+n^2}\le1/\sqrt2<0.8$. For an axis the two projected radii sum to more than $1/2$. Adding obstacles preserves finite horizon.

Add the following three scatterers inside the free patch around $(1/2,0)$, with coordinates understood modulo one.

* $A,B$ are ellipses centered at $(0.49,0),(0.51,0)$ with horizontal semiaxis $10^{-6}$ and vertical semiaxis $10^{-3}$.
* $C$ is a disk centered at $(0.5,0.02)$ of radius $10^{-4}$.

The small triangle of centers thickened by $10^{-3}$ misses all background disks and all other translates of the three scatterers. Each altitude exceeds $2\cdot10^{-3}$, so the convex hull of each pair misses the third. The closest distance is $\ell=0.02-2\cdot10^{-6}$ between the horizontal poles of $A,B$. Indeed distances to $C$ are at least $\sqrt{0.01^2+0.02^2}-0.0011$, and all gaps with the background or nonlocal translates exceed $0.08$. The ellipse curvature is $ab/(a^2\sin^2 v+b^2\cos^2 v)^{3/2}$ for semiaxes $a,b$ and parameter $v$. Its minimum $K=1$ occurs at these poles. The regular normal shuttle $AB$ realizes the matrix $M$ on every leg. Its positive eigenline is the unstable line, so its exponent is $\log\rho$.

Consider bi-infinite strings alternating $A$ with either $B$ or $C$. We give the coding and regularity details to control the cost of arbitrarily rare excursions. For a finite string minimize the sum of distances of successive points in the corresponding **filled** obstacles, fixing the two endpoints. At an interior index, the chord between the two neighbors misses the entire obstacle (also if the neighbors have the same label). The gradient of length cannot vanish. The minimizing point is on the boundary and its gradient is a negative multiple of the outward normal. The two unit directions therefore satisfy specular reflection with both rays exterior. The multiple is $2\cos\varphi$ and is bounded away from zero by compactness and the same chord exclusion. All open flight segments are clear by convexity and the pair-hull condition. Compactness along longer strings produces a bi-infinite regular orbit.

For uniqueness let two orbits agree in symbols from $l$ through $r$, with impact points $x_i,y_i$, distances $d_i=|x_i-y_i|$, and length gradients $G_i$ at interior indices. Uniform strict convexity gives

$$
 (G_i(x)-G_i(y))\cdot(x_i-y_i)\le -c_1 d_i^2,\qquad c_1>0.
$$

Indeed each supporting normal at $x_i$ has dot product at least a positive constant times $d_i^2$ with $x_i-y_i$, by the curvature bound locally and compactness off the diagonal. Sum over the interior. Contributions of edges with both ends included are nonnegative by convexity of Euclidean distance as a function of the pair. At either boundary edge, fixing the outside endpoint first leaves a nonnegative term by the same convexity. Changing that endpoint costs at most $C d_l d_{l+1}$ or $C d_r d_{r-1}$ by positive separation. Absorbing half the interior sum yields

$$
 \sum_{l<i<r}d_i^2\le C_2(d_l^2+d_r^2).
$$

The initial interior sum is uniformly bounded. Each subsequent removal of the two outermost indices reduces the remaining sum by a factor at most $C_2/(1+C_2)$. Thus the central collision and its direction agree up to exponentially small error for strings agreeing on a long centered block. This proves uniqueness and Hölder dependence in the symbolic metric.

The log unstable Jacobian on the resulting compact set has exponentially decaying centered variations as well. For agreement on $[-n,n]$, propagate the slope from $-\lfloor n/2\rfloor$. The effect of its initial value is exponentially small by §4, and the orbit data on this half block differ exponentially little by the preceding estimate. The summable slope convolution and smooth one-step Jacobian away from grazing give the claim.

Choose $C$ independently with probability $\epsilon$ at each optional place and take a uniform choice of the two phases. The coding is injective since labels are observable. Entropy per collision is $H_2(\epsilon)/2$, where $H_2$ is binary entropy in nats, by looking at the second iterate. Compare with the $AB$ shuttle in the same phase. If the nearest $C$ is $j$ steps away, the log Jacobian difference is bounded by $D\eta^j$ with $\eta<1$ (increase $D$ for $j=0,1$). Its expectation in absolute value is at most $D'\epsilon$ by summing over possible defect sites. Therefore

$$
 P(t)+t\log\rho\ge H_2(\epsilon)/2-tD'\epsilon>0
$$

for each finite $t>0$ by taking $\epsilon$ small enough. This proves $t_\rho=\infty$ for this table. The periodic orbit by itself would only give the weak inequality.

The protected local geometry follows the approach used in [PC-14355, submission 9612](https://github.com/OpenRSI-Foundation/physics-commons/issues/9612). The flattened poles, the matching extremal matrix and the entropy comparison are used here for the pressure question. The derivation above is self-contained for the example apart from the general spectral implication in §4.
