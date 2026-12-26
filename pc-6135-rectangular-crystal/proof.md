# Rectangular crystallization for smooth radial pair interactions with a weak long-range part

## 1. Statement and explicit hypotheses

Consider $N$ freely placed identical particles in $\mathbb R^2$, with energy $E_V(X)=\sum_{i<j}V(|x_i-x_j|)$ and infinite cost for coincidences. This is a sufficient-class result for [PC-6135](https://openrsi.foundation/openrsi-physics/commons/p/PC-006135/). The construction is selective. Its target is an unequal-sided rectangular crystal formed under isotropic forces, with neither an underlying grid nor an imposed density.

Put $l=0.999$, $\delta=10^{-4}$, $1.009\le b\le1.010$, $c=\sqrt{1+b^2}$. Denote the closed intervals of radius $\delta$ about $1,b,c$ by $A,B,C$. Set
$$
 F=([l,1.98]\setminus(A\cup B\cup C))\ \cup\ [2.006,2.012].
$$
Use a smooth reference potential $V_0$ satisfying the following conditions on $r\ge 0.9$.

1. On $A,B$ it is bounded below by $-1+(r-s)^2$, with $s=1,b$ respectively. On $C$ it is bounded below by $(r^2-c^2)^2$. Each bound is an equality in the central half of its interval.
2. Outside $A\cup B$ it is nonnegative. On $F$ it is at least 16. On $[0.9,l]$ it is at least $80/r^2$.
3. It vanishes for $r\ge2.1$ and on the two intervals of radius $10^{-4}$ about $2,2b$.

For a smooth $V$ on $(0,\infty)$ require $V(r)\ge40/r^2$ for $r\le l$. Write $V=V_0+W$ on $[0.9,\infty)$ and require
$$
 \max_{j=0,1,2}\sup_{r\ge0.9} r^{6+j}|W^{(j)}(r)|\le\varepsilon=10^{-32}. \tag{1}
$$
For attainment assume also $V(r)\le0$ for all sufficiently large $r$. A repulsive force near zero can be imposed as well. The constants are conservative. Section 7 gives examples, including an open set in a finite-dimensional family of real analytic interactions. The smallness applies to the perturbation, not to the bulk attraction.

**Theorem.** Under these hypotheses the potential is stable and every $N$ has a free minimizer. In the box
$$
 |a-1|\le10^{-6},\qquad |d-b|\le10^{-6}
$$
there is a unique minimizer $(a,d)$ of the full rectangular lattice energy
$$
 e(a,d)=\frac12\sum_{z\in\mathbb Z^2\setminus\{0\}} V(|Lz|),\qquad L=\operatorname{diag}(a,d).
$$
Its sides are unequal. Write $e_*=e(a,d)$ at this minimizer. Then
$$
 \min_{\#X=N} E_V(X)=N e_*+\Theta(\sqrt N).
$$
For **every** sequence of exact minimizers with $N\to\infty$, translations by particle centers give a subsequence converging locally weakly as counting measures to the counting measure of $Q L\mathbb Z^2$ for some fixed rotation $Q$. The full group of periods is this rank-two lattice. There is no rescaling. More quantitatively, around all but $o(N)$ centers, the two-sided matching error in any radii $1\le t_N=o(N^{1/10})$ tends to zero, allowing orientation to depend on the center. Each point of either set inside the radius is compared with the other whole set. A single orientation for the entire finite cluster is not asserted.

## 2. Separation, reference shape and local geometry

If a configuration has minimum pair distance $0<\rho<l$, a closest pair contributes at least $40/\rho^2$. Around one endpoint there are at most $(1+4.2/\rho)^2<28/\rho^2$ particles within 2.1, by disjoint disks of radius $\rho/2$. The negative contribution of $V_0$ on $r\ge l$ is at worst minus one per such particle. The perturbation on $[l,1]$ costs at most $20\varepsilon/\rho^2$, and on $[2^k,2^{k+1}]$, $k\ge0$, at most $25\varepsilon 2^{-4k}/\rho^2$, by the same packing bound. Thus incident energy is strictly positive. Move the endpoint far enough that all new interactions are nonpositive and no new close pair occurs. Iteration strictly lowers the energy until separation is at least $l$. This suffices for lower bounds. For attainment at fixed $N$ take a separated minimizing sequence, passing to a subsequence with every distance convergent in $[l,\infty]$. Equivalence classes of bounded mutual distance have convergent shapes after translation and subselection. Cross-class energies tend to zero. Placing these finitely many limiting pieces sufficiently far apart attains at most the infimum and hence exactly the infimum. All minimizers are separated.

Throughout the box in Section 1 one has
$$
 e=e_0+w,\quad e_0=-2+(a-1)^2+(d-b)^2+2g^2,\quad
 g=a^2+d^2-c^2,\qquad w=\tfrac12\sum_{z\ne0}W(|Lz|).
$$
Indeed $|g|<5\cdot10^{-6}$, the four diagonals stay in the equality interval, the doubled sides cost zero for $V_0$, and every remaining distance exceeds 2.1. The Hessian of $e_0$ is at least $(2-8|g|)I$. The absolute value, gradient norm and Hessian norm of $w$ are each at most $100\varepsilon$. For derivative order $j$ bound a summand before the half factor by $\varepsilon |Lz|^{-6-j}|z|^j$ using the radial Hessian and count $8k$ offsets with max norm $k$. This justifies differentiation. The boundary has an $e_0$ increase of at least $10^{-12}$ over the center. The minimum is unique, interior, and
$$
 \nabla e_0+\nabla w=0. \tag{2}
$$
Below, $a,d,L,g$ are fixed at this choice.

Call pairs at distances in $A\cup B$ bonds. At any center the cosine of the minor angle between two bonds of lengths $r,s$ with neighbor chord $q$ is $(r^2+s^2-q^2)/(2rs)$. It increases in each radius for $l\le r,s\le h=1.011$, $q\ge l$, since $2l^2>h^2$. It decreases in $q$, so every angle exceeds $54^\circ$ and every degree is at most six. Call a center bad if any two bond neighbors form a pair in $F$. If there are $M$ pairs in $F$, at most $6M$ centers are bad by counting common bond neighbors via one endpoint.

**Local recognition.** A nonbad center of degree at least four has exactly four bonds, alternating $A,B$, with each consecutive chord in $C$. Call these centers regular.

To see this, for *any* two bond neighbors of a nonbad center, endpoint bounds and $C\subset [1.420,1.423]$ give

| Chord | Cosine | Class |
|---|---|---|
| $A\cup B$ | $[0.48,0.52]$ | S |
| $C$ | $[-0.03,0.03]$ | R |
| $>1.98$ | $<-0.91$ | L |

A reflex cyclic gap at degree at least four has complement larger than $3\cdot54^\circ$, so is L. Each L gap exceeds $150^\circ$ and each R gap exceeds $80^\circ$. S cannot be adjacent to S or R. Indeed the skipped chord would have cosine of the sum. For S with S this lies between $2(0.48)^2-1$ and $2(0.52)^2-1$. For S with R it lies between $-0.52\cdot0.03-0.88$ and $0.52\cdot0.03-0.85\cdot0.99$. Both intervals are inside $(-0.91,-0.03)$. Two flanking L gaps are impossible with at least four gaps. Thus S is absent. One L and at least three more gaps each exceeding $80^\circ$ are impossible. Exactly four R gaps remain.

Opposite radii $r,s$ have angular cosine at most $2(0.03)^2-1$. Their chord satisfies
$$
 (r+s)^2(1-0.03^2)\le q^2\le(r+s)^2.
$$
Mixed types would give $2.0088\le r+s\le2.0102$ and thus a forbidden chord in $[2.006,2.012]$. Four A radii force every gap above a right angle since $2(1+\delta)^2<1.420^2$. Four B radii force all below since $2(b-\delta)^2>1.423^2$. Hence the types alternate.

Each chord in $C$ has at most two common bond neighbors. In coordinates with endpoints $(\pm q/2,0)$, a common neighbor has $|x|\le(h^2-l^2)/(2q)<0.009$ and $0.68<|y|<0.75$ by its distances to the endpoints. Two on the same side would violate separation. This bounds the multiplicity needed below.

## 3. A local lower bound with two linear terms

Restrict now to a configuration with separation at least $l$. Let $G$ be the regular centers and $D=N-|G|$. At $i\in G$, list the bonds cyclically from one A bond. Let $t_j$ be the target length ($a,d,a,d$ in that order), $r_j=t_j+u_j$ the actual length and $\pi/2+\psi_j$ the following angle, in radians. Write
$$
 \tau_i=\sum_{j=0}^3(u_j^2+\psi_j^2),\quad T=\sum_{i\in G}\tau_i,\qquad
 \ell_i=\left((u_0+u_2)/2,(u_1+u_3)/2\right).
$$
In particular $\sum_j\psi_j=0$ and $|\psi_j|\le0.031$. Subscripts are cyclic. With
$$
 g_j=r_j^2+r_{j+1}^2+2r_jr_{j+1}\sin\psi_j-c^2,\qquad H_j=g_j-g,
$$
half of each incident reference energy and half of each consecutive chord energy are bounded from below in sum by
$$
 S_i=\tfrac12\sum_j[-1+(r_j-s_j)^2+g_j^2],\qquad s_j=1,b,1,b.
$$
No bond is a C chord. The chord multiplicity bound in Section 2 permits these charges even if some chords occur only once, because C energies are nonnegative.

We claim
$$
 S_i\ge e_0+\nabla e_0\cdot\ell_i+\tau_i/200. \tag{3}
$$
Indeed $2r_j r_{j+1}|\sin\psi_j|\ge|\psi_j|$, so
$|\psi_j|\le |H_j|+3|u_j|+3|u_{j+1}|$ and $\tau_i\le60\sum_j(u_j^2+H_j^2)$. Subtracting $2t_j u_j+2t_{j+1}u_{j+1}+2ad\psi_j$ from $H_j$ leaves at most
$6(u_j^2+u_{j+1}^2+\psi_j^2)$ in absolute value, by $|\sin x-x|\le |x|^3/6$ and $2|xy|\le x^2+y^2$. Expanding $S_i$, the linear angle terms vanish on summation. The remaining linear terms are exactly $\nabla e_0\cdot\ell_i$ (the diagonal contribution is $8g\,(a\ell_{i,1}+d\ell_{i,2})$). The remainder is at least $(1/120-12|g|)\tau_i>\tau_i/200$ for positive strain, with equality at zero in (3).

At the other centers charge half incident bonds at cost at least minus half the degree. Relative to $e_0\le-1.999$, degrees at most three gain at least 0.499, higher degrees lose at most 1.001. There are at most $6M$ of the latter. Penalty pairs in $F$ are disjoint from both bond and C charges. Their $16M$ pays for these losses with at least $0.4$ per nonregular center left. Other unused costs are nonnegative. Consequently
$$
 E_{V_0}(X)\ge N e_0+\nabla e_0\cdot\sum_{i\in G}\ell_i+0.4D+T/200. \tag{4}
$$

## 4. Coordinates away from defects

The following construction is on a separated finite set. Work at a dyadic $R=1,2,4,\ldots$. Set $U_i=\sum_{j\in G,\ |x_j-x_i|\le20R}\tau_j$. Call $i$ usable at this scale if the same closed ball has no nonregular particle and $RU_i\le10^{-12}$. Write $B_R$ for the number of unusable centers. Packing gives
$$
 \sum_i U_i\le2000R^2 T,\qquad B_R\le2000R^2 D+2\cdot10^{15}R^3 T. \tag{5}
$$

At a regular point there are two frames $Q\in SO(2)$, choosing one of its A bonds for the positive first axis and rotating that direction counterclockwise by a right angle for the second. Label the four bonds by $\pm e_1,\pm e_2$ in cyclic order. The direction error relative to a label is at most $2\sqrt{\tau_i}$ by Cauchy-Schwarz. On following a step $s$ to another regular point, choose its unique frame for which the reverse edge is labeled $-s$. This operation is invertible on its image, since the two frames at the same vertex interchange both signs and the reverse step is prescribed. Angular drift between these frames is at most $2(\sqrt{\tau_i}+\sqrt{\tau_j})$.

Fix a usable center and one of its frames $Q$. We construct coordinates $p_z$ (physical positions) for integer $z\in[-4R,4R]^2$ with $p_0=x_i$. Walk by any coordinate-monotone shortest path from zero. Every vertex stays within $20R$. Up to any first repetition, the drift from the starting frame at each departure is at most
$4\sqrt{(8R+1)U_i}\le12\sqrt{RU_i}$, since the departures so far are distinct. All steps therefore have positive projection on the starting-frame vector with the signs of the two target coordinates (take zero for an unused coordinate). This excludes a first repetition, including at the last arrival. The drift estimate applies throughout. In particular each actual step differs from $QLs$ by at most $40\sqrt{RU_i}$, and its angle with $Qs$ differs by at most $30\sqrt{RU_i}$.

Swapping two consecutive perpendicular steps gives endpoints within $160\sqrt{RU_i}<l$ of each other by comparison with their common ideal displacement. They must coincide. The transported frames there coincide too, since they are close to the initial one and the two available choices are almost opposite. Adjacent swaps give path independence. This also proves that a positive coordinate step between *any* two adjacent indices in the square gives the assigned edge and frame. One of the two orders is outward in that coordinate, and the other is its inverse. For instance, a row step to the right at negative first coordinate reverses an outward step to the left.

Interpolate $Q^t(p_z-x_i)=Lz+f(z)$ affinely on the two right triangles in each unit square. The two coordinate derivative bounds give $\operatorname{Lip} f\le60\sqrt{RU_i}$. Thus this chart is injective and
$$
 |f(z)|\le400 R\sqrt{RU_i}. \tag{6}
$$
It contains every particle up to physical distance $2R$. Indeed for $|y|\le2R$ the map $z\mapsto L^{-1}(y-f(z))$ is a contraction of the closed square into itself, using $f(0)=0$ and $\|L^{-1}\|<1.01$. Round its fixed point to a nearest integer point there. The image changes by at most $(1.011+0.001)/\sqrt2<l$. If $x_i+Qy$ is a particle it must equal that integer image. This rules out extra particles without assuming a global labeling or excluding grain boundaries.

Finally, for any fixed offset $z$ in the square, the map from usable framed centers to the framed particle at $z$ is injective. Choose one fixed word to reach $z$ and reverse its signed steps from the final frame. This does not require the target to be usable, only the regularity of the vertices along the word.

## 5. Uniform perturbation estimate

We prove
$$
 \left|E_W(X)-Nw-\nabla w\cdot\sum_{i\in G}\ell_i\right|
 \le10^{27}\varepsilon(D+T). \tag{7}
$$
Use a radial $C^2$ cutoff $\chi$ equal to 1 up to 1, zero from 2 on, with values in $[0,1]$ and derivatives through order two bounded by 100. For example on $[1,2]$ take $1-10t^3+15t^4-6t^5$ with $t=r-1$. Let $W_1(r)=\chi(r)W(r)$ and $W_R(r)=[\chi(r/R)-\chi(2r/R)]W(r)$ for dyadic $R\ge2$. Write $P_R(v)=W_R(|v|)$ and let $w_R$ be its lattice energy per particle. The sum telescopes. In the region $|v|\ge0.9$ we have
$$
 \|D^j P_R(v)\|\le 10^6\varepsilon R^{-6-j},\qquad j=0,1,2, \tag{8}
$$
by (1), the radial Hessian formula and the cutoff bounds. For $R\ge2$ the support is confined to $[R/2,2R]$. All relevant lattice sums and their first derivatives are absolutely summable across scales.

At an unusable center, the difference between its half-sum of actual interactions and $w_R$ is bounded by $10^8\varepsilon R^{-4}$ by packing ($<30R^2$ particles within $2R$ in each configuration). At a usable center the actual sum and the lattice sum may both be taken over the same square of indices from Section 4, omitting zero. Some terms vanish. Taylor expansion gives their difference as
$$
 \tfrac12\sum_{z\ne0}\nabla P_R(Lz)\cdot f(z)
$$
up to $10^{13}\varepsilon R^{-3}U_i$. Indeed there are at most $81R^2$ indices and (6), (8) apply. Each Taylor segment stays above radius 0.9 by the Lipschitz estimate relative to $f(0)=0$.

**Two reflections.** For the horizontal part pair $(m,n)$ with $(-m,n)$, $m>0$. The contribution is
$$
 \tfrac12\partial_1 P_R(L(m,n))
 \sum_{k=-m}^{m-1}\big[(Qe_1)\cdot(p_{(k+1,n)}-p_{(k,n)})-a\big].
$$
Here $L(m,n)$ means the vector $(am,dn)$. This exact telescoping eliminates transverse displacements. For the vertical part pair $(m,n)$ with $(m,-n)$, $n>0$, and use the vertical column at $m$. Zero components have zero derivative. Replacing a projection of an edge by the actual edge length costs at most $1000 R U_i$ by the angle bound in Section 4 and $1-\cos t\le t^2/2$. Including both components, there are at most $2\cdot81R^2\cdot8R$ edge occurrences per center, so the projection replacement costs at most $10^{13}\varepsilon R^{-3}U_i$.

**Reindexing.** Average the expansions over both starting frames. For a fixed row term, its starting offset $(k,n)$ sends framed usable centers injectively into framed regular centers, by Section 4. The edge used there is the positive horizontal bond in the transported frame. Replacing the image by all framed regular centers misses at most $2B_R$ terms before averaging, each length deviation bounded by one. The new sum of deviations after the frame average is $\sum_{i\in G}\ell_{i,1}$. The same argument gives the second component. The coefficient for the first sum is
$$
 \tfrac12\sum_{m>0,n}2m\,\partial_1 P_R(L(m,n))=\partial_a w_R.
$$
The vertical coefficient is $\partial_d w_R$. Only the indicated square of indices is needed since all other derivatives vanish. This reindexing costs at most $2\cdot10^9\varepsilon R^{-4}B_R$ by the same count. The errors are summed in absolute value, with no cancellation assumed between defects.

Combining these estimates at scale $R$ bounds the absolute error by
$$
 3\cdot10^9\varepsilon R^{-4}B_R+
 2\cdot10^{13}\varepsilon R^{-3}\sum_i U_i
 \ \le\ 10^{26}\varepsilon R^{-1}(D+T)
$$
by (5). Summing the geometric series proves (7). In particular no term of size $\varepsilon N$ is discarded.

## 6. Energy and typical particles

For every separated configuration, (2), (4), and (7) give
$$
 E_V(X)-Ne_*\ \ge\ 0.39D+0.004 T. \tag{9}
$$
This proves stability by Section 2. There must be at least a constant times $\sqrt N$ nonregular centers. Take the union of the closed unit disks centered at the particles. No point of a regular center's unit circle is exposed. A bond makes angle at most $(\pi/2+0.031)/2$ to its radius, so the circle point is strictly inside that neighbor's unit disk by the cosine rule. Each coordinate projection of the union is therefore covered by the projections of the $D$ nonregular disks (take an extreme point on each perpendicular line). Its area is at most $4D^2$, and at least $N\pi(l/2)^2$ by separation.

For an upper bound take lattice sites in consecutive columns of height $\lfloor\sqrt N\rfloor$, allowing one partial last column. Every row and column is contiguous. The number of sites whose translate by $z=(m,n)$ is missing is bounded by $O(\sqrt N)(|m|+|n|)$, by telescoping unit translations of the indicator in $\ell^1$. Since $\sum_{z\ne0}|z|\,|V(|Lz|)|<\infty$, the absolute boundary correction to $Ne_*$ is $O(\sqrt N)$. Thus both bounds on the minimum hold and $D+T=O(\sqrt N)$ on minimizers.

Given $t_N$ as in Section 1 take the smallest dyadic $R\ge t_N$. Outside $O(R^2 D)$ centers the $20R$ ball contains only regular points. Also
$$
 N^{-1}\sum_i R^3 U_i\le 2000 R^5 T/N\longrightarrow0.
$$
Therefore outside $o(N)$ centers, $R^3 U_i$ tends uniformly to zero (exclude values larger than the square root of its mean). These centers eventually are usable since $RU_i\le R^3U_i$. Equations (5)–(6) and the covering argument give two-sided matching with error tending to zero. For local convergence take, for example, $t_N=N^{1/12}$. Choose such a particle for each large $N$ and a subsequence of its frames converging to $Q$. For each fixed compactly supported continuous test function only a bounded set of lattice indices can contribute by the uniform lower Lipschitz bound and coverage. The matched positions converge, so the translated counting measures converge locally weakly without rotating the configurations. The limit is nonzero and locally finite. Its periods are exactly $Q L\mathbb Z^2$, since each period sends the origin to its support and all lattice vectors are periods.

## 7. Smooth and real analytic examples

Let $H_{u,v}(r)=p(v-r)/(p(v-r)+p(r-u))$ for $u<v$, where $p(t)=\exp(-1/t)$ for $t>0$ and 0 otherwise. This cutoff is 1 up to $u$ and 0 from $v$ on. Write $\phi_s=H_{\delta/2,\delta}(|r-s|)$, and $B_s=-1+(r-s)^2$ for $s=1,b$, $B_c=(r^2-c^2)^2$. Put
$$
 V_0=16H_{1.98,1.99}(r)\left(1-\sum_{s=1,b,c}\phi_s\right)
 +\sum_{s=1,b,c}\phi_s B_s+
 \frac{80}{r^2}H_{0.999,0.9998}(r)
 +16(1-H_{2.004,2.006}(r))H_{2.012,2.014}(r).
$$
The three supports of the $\phi_s$ are disjoint, the core cutoff ends below $A$, and $2b\ge2.018$. This verifies the reference conditions. The choice
$$
 V(r)=V_0(r)-\lambda r^{-6}\big(1-H_{0.8,0.9}(r)\big),
 \qquad 0<\lambda<\varepsilon/100
$$
has a strictly repulsive force near zero and an exact attractive inverse-sixth tail. Condition (1) follows from the factors $1,6,42$. This changes the preferred rectangle: at $(1,b)$ the derivative of $w$ is strictly positive in both coordinates by summation. In particular the reference rectangle is no longer stationary. The example is part of a neighborhood in the weighted exterior $C^2$ norm, with the core lower bound retained. Small enough changes preserve the strictly negative tail by comparison with $\lambda r^{-6}$.

The two spacings need not move in fixed proportion. Add two small independent smooth functions supported strictly inside the central halves of $A,B$, equal there near the entire respective spacing boxes to $\alpha(r-1)$ and $\gamma(r-b)$. Their contribution to the lattice energy throughout the box is $\alpha(a-1)+\gamma(d-b)$. Their amplitudes can be taken small enough for (1). By the positive definite Hessian and the implicit function theorem, the derivative of the pair of spacings with respect to $(\alpha,\gamma)$ is minus the inverse Hessian, of rank two.

**Analytic subfamily.** There is an integer $K$ and a nonempty open set of real coefficients for
$$
 V(r)=x^3 P(x),\qquad x=r^{-2},\qquad P(x)=\sum_{j=0}^{K}p_j x^j,\qquad p_0<0,\quad p_K>0 .
$$
Here is an existence argument, with no small-degree claim. On $[0,M]$, $M=0.9^{-2}$, set $A_0(x)=x^{-3}V_0(x^{-1/2})$ at positive $x$ and extend by zero near zero. Approximate $A_0-\lambda$ in $C^2[0,M]$ by a polynomial $P_0$, for example by uniformly approximating the second derivative and integrating twice with matching initial data. If the approximation error is $H$, then the errors in the three weighted derivatives in (1) are bounded by the suprema of
$$
 |H|,\quad |6H+2xH'|,\quad |42H+30xH'+4x^2H''|.
$$
Choose the approximation close enough to give strict margins in (1), $P_0(0)<0$ and $x^2P_0(x)>40$ throughout $[l^{-2},M]$. The latter follows from the core margin $80/r^2$ of the reference. Continuity extends this last inequality to $M+\eta$ for some $\eta>0$.

Add $K^{-3}(x/M)^K$ to $P_0$ with $K>\deg P_0$. Its $C^2[0,M]$ norm tends to zero and it is positive for $x>0$. For large enough $K$ it dominates $|P_0(x)|+40/x^2$ on $[M+\eta,\infty)$: bound the latter by a constant times $(x/M)^{\deg P_0}$ and use the exponential factor at the left endpoint. Thus all conditions hold strictly. They persist in a coefficient neighborhood at this fixed degree. For the unbounded core interval this follows by keeping the leading coefficient positive and bounding the remaining coefficients uniformly, then using compactness on the remaining bounded interval. These analytic examples have strictly repulsive force near zero and attractive force for sufficiently large radii.

## 8. Scope and relation to other constructions

The proof concerns the free-space minimum over **all** finite point sets, not just a lattice variational problem. The constrained minimization over two spacings calibrates the reference in a lower bound valid on arbitrary sets. The result supplies a special family for the written question. The potentials are designed, with narrow wells, a second barrier and a very small proven perturbation radius. They are not calibrated to a particular material. The theorem gives no result for the standard planar 12–6 Lennard–Jones potential or for generic single wells.

- For context see [Blanc–Lewin, The crystallization conjecture](https://arxiv.org/abs/1504.01153). [Bétermin, De Luca and Petrache](https://arxiv.org/abs/1907.06105) treat a square lattice under different hypotheses. [Zhang, Stillinger and Torquato](https://arxiv.org/abs/1403.1159) study inverse design with isotropic interactions including rectangular targets at imposed pressure. Their numerical examples motivate this choice of symmetry. We do not identify our potentials or aspect ratios with theirs.
- [PC-6135 #510](https://github.com/OpenRSI-Foundation/physics-commons/issues/510) concerns FCC, including a [finite-range perturbation theorem](https://github.com/WillyNilsson/open-math-agents/blob/c87942c54f9b11d62e88c70fb612cec7d1c73847/research/pc6135_fcc/OPEN_CLASS_THEOREM.md). [#931](https://github.com/OpenRSI-Foundation/physics-commons/issues/931), [revision 3](https://github.com/user-attachments/files/36337656/PC6135_v3.zip), already treats a BCC construction with inverse-sixth attraction, frame transport, reindexing at successive scales and an analytic extension. These are important methodological precedents for Sections 4–7. Here two signed stresses have to be accounted for separately. The row and column reflections replace cubic symmetry. The strain-dependent exclusion in (5) exploits dimension two. [#6981](https://github.com/OpenRSI-Foundation/physics-commons/issues/6981) treats triangular order in different potential families. No correctness claim for another submission is needed.
- The geometric accounting was motivated by [PC-8674 #4421](https://github.com/OpenRSI-Foundation/physics-commons/issues/4421). Here we use a forbidden chord of bounded multiplicity and a quadratic local energy, without importing its hypotheses or conclusion.
