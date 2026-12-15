# The leading free-volume law for the unlabelled planar gas

Denis Titov · Independent researcher · Physics Commons Problem 57

This is the main argument. The geometric estimates used in it are proved in [the companion note](proof.md), Sections 2, 5 and 6. It applies to the full continuum hard-disk ensemble. No crystalline labelling or constraint on defects is part of the ensemble. All statements are proposed for independent mathematical review.

## 1. Thermodynamic result

Use minimum separation one, $a=\sqrt3/2$, dimensionless pressure $p(z)$ and activity $z=e^u$ with the Lebesgue normalization of the companion note. There is a finite constant $s_\triangle$, given by the pinned polytopes below, such that
$$
 a\,p(e^u)=u-2\log u+s_\triangle-2+o(1)
 \qquad (u\to\infty). \tag{1}
$$
For the density $\rho$ of **any** stationary Gibbs law at this activity,
$$
 u(1-a\rho)=2+o(1),\qquad
 \frac{p(z)}{\rho}\left(\frac{1}{a\rho}-1\right)=2+o(1). \tag{2}
$$
The second formula is the leading two-dimensional free-volume law with relative free area $(A-aN)/(aN)$ at density $N/A$. The constant term in (1) matters here. A bounded error alone does not give (2). We do not differentiate an asymptotic remainder. We do not claim a value in closed form for $s_\triangle$, a series in the free area, or a phase transition at a fixed finite activity.

## 2. Auxiliary pinned polytopes

Write $\mathcal L=\mathbb Z e_1+\mathbb Z e_2$, $e_1=(1,0)$, $e_2=(1/2,\sqrt3/2)$. Let $B_k$ be the lattice rhombus $0\le i,j\le k$ in this basis. For each interior vertex $q$ let $\phi_q\in\mathbb R^2$ vary, setting $\phi_q=0$ on its boundary. For each nearest-neighbour edge $e=(q,q+d)$ in $B_k$ require
$$
 d\cdot(\phi_{q+d}-\phi_q)\ge -b_e.
$$
The orientation of an edge does not affect this definition. Write $\mathcal P_k(b)$ for this polytope, with $m_k=(k-1)^2$ free sites, and define
$$
 s_k=k^{-2}\log|\mathcal P_k(\mathbf 1)|.
$$
Volume is ordinary $2m_k$-dimensional Lebesgue volume. For strictly positive slacks the polytope has interior and is bounded. In fact the $e_1$ component on each horizontal row and the $e_2$ component on each parallel-to-$e_2$ row are bounded by summing from the two pinned ends. For unit slacks each absolute projection is at most $k$. The $k$ nonnegative successive increments plus one on a pinned row sum to $k$, so the row volume in the $k-1$ interior projections is $k^{k-1}/(k-1)!$ by a triangular change of variables. Using both sets of rows and ignoring the diagonal constraints gives
$$
 (\pi/16)^{m_k}\le|\mathcal P_k(\mathbf1)|
 \le a^{-m_k}\left(\frac{k^{k-1}}{(k-1)!}\right)^{2(k-1)}.
$$
The lower bound uses displacements in disks of radius $1/4$. In particular $s_k$ is bounded.

Write $F_k(b)=\log|\mathcal P_k(b)|$. It is coordinatewise increasing and concave, by Minkowski addition of feasible fields followed by Brunn–Minkowski and the arithmetic-geometric mean inequality. It is continuous for positive $b$ (also by squeezing between scalar multiples). In particular
$$
 F_k(\lambda\mathbf1)=k^2s_k+2m_k\log\lambda,\quad\lambda>0. \tag{3}
$$
We will prove convergence of $s_k$ as part of the proof of (1).

## 3. Lower bound by independent tiles

Fix an integer $k\ge2$ and $\eta=1/k$. Take the lattice dilated by $1+1/u$ and tile its index set by translates of $B_k$ with periods $k e_1,k e_2$. A site has position $(1+1/u)q+\phi_q/u$. Independently on each tile take the interior displacements in $(1-\eta)\mathcal P_k(\mathbf1)$. Independently at every shared boundary site use a disk of radius $\eta/4$ for its displacement, counted only once. Nearest neighbours have projected separation at least one. Indeed the margin $\eta/u$ remaining with pinned boundary absorbs the two possible endpoint changes. Every edge is covered by a closed tile since each index changes by at most one. All other lattice distances before dilation are at least $\sqrt3$, and for fixed $k$ the displacements are bounded uniformly. Thus all constraints hold for sufficiently large $u$.

Take a large block of whole tiles inside the square with a constant physical boundary clearance, discarding the outer cut tiles. At fixed $k,u$ the site count divided by $L^2$ tends to $1/[a(1+1/u)^2]$. One can use the whole parallelograms of the tiling contained in the trimmed square, whose omitted strip has width $O(k)$ at fixed $u$. The fraction of interior sites tends to $m_k/k^2$. The site locations are in disjoint small neighbourhoods for large enough $u$ at fixed $k$, so the label factorial cancels. The log contribution per site, including activity and scaling, is
$$
 u-2\log u+s_k+
 \frac{2m_k}{k^2}\log(1-\eta)+
 \left(1-\frac{m_k}{k^2}\right)\log\big(\pi\eta^2/16\big)+o_L(1).
$$
It follows, taking $L\to\infty$ first, then $u\to\infty$ for each fixed $k$, that
$$
 \liminf_{u\to\infty}\big(a\,p(e^u)-u+2\log u\big)
 \ge \limsup_{k\to\infty}s_k-2. \tag{4}
$$

## 4. Upper bound preparation. A subexponential family of frames

Use the free square of side $L$ and its periodic lift of side $L+2$, $A=(L+2)^2$. For a given $n\ge1$ put $D=A-an$, $\alpha=uD/(an)$. We take $L\to\infty$ first, always allowing $L\ge u^3$ in estimates. The empty sector is harmless. It suffices to consider
$$
 D/A\le 5\log u/u,\qquad 0\le\alpha\le 10\log u. \tag{5}
$$
Indeed the unweighted configuration volume in any sector is at most $\exp(L^2)$ by the ideal gas, so the excluded sectors are below the main exponent by order $L^2\log u$. The number of sectors is at most $1+A/a$ by (4) in the companion note. The second bound in (5) follows from the first for large $u$.

Take $k=\lceil(\log u)^2\rceil$, $K=k^3$ and $\tau=u^{-3/4}$. Use disjoint axis-parallel squares of side $K$ leaving only a strip of area $O(KL)$. In the notation of Sections 5–6 of the companion note, keep a square of centre $x_0$ if its integral of $b$ on $x_0+U_{20K}$ is at most $\tau$. By (6) there and bounded overlap on the torus, at most $C D/\tau$ squares are dropped. Hence the total dropped area fraction including the strip is at most
$$
 C\big(K^2 u^{-1/4}\log u+K/L\big)=o(1/\log u).
$$

On every kept square the mesh construction in that note, with $R=K$, gives a developing map $y$ to the unit triangular lattice. The gradient differs uniformly from one rotation by $C\tau$ by (8) and the near-equilateral bound on every triangle. This only uses the elementary bounds up to (8) there. Adjust $y$ by a lattice translation so $y(x_0)$ belongs to one fixed fundamental parallelogram. Round the rotation angle and both phase coordinates to precision $1/u$ to get an affine isometry $p_j$ from physical space to index space for this square $j$. We have
$$
 \|\nabla y-\nabla p_j\|_\infty\le C\tau,\qquad
 \|y-p_j\|_\infty\le C K\tau=o(1)
$$
on the square, by integrating along segments from its centre. There are at most $C u^3$ choices of rounded frame per kept square. Including drop flags, the total log count is $O((L^2/K^2)\log u)=o(n)$.

Use **all** labels in $I_j=\{q\in\mathcal L:p_j^{-1}q\text{ lies in the square at distance greater than }2\text{ from its boundary}\}$. The square here is the physical square of side $K$. Every such lattice point has a unique actual centre $x_q$ with $y(x_q)=q$, by the uniform closeness and injectivity (apply the fixed-point argument of the companion note on a unit ball about $p_j^{-1}q$). Each is within $o(1)$ of its nominal position. For an edge between labels in $I_j$,
$$
 U_q=u(p_j(x_q)-q),\qquad
 |U_{q+d}-U_q|\le C u\tau.
 \tag{6}
$$
This follows by integrating $\nabla p_j-\nabla y$ on the segment between the two actual centres, of length at most two. We use $U_q$ only for the scaled displacement here. Each label has $|U_q|\le u$ for large $u$.

The number of labels per kept square is $K^2/a+O(K)$ uniformly in the frame, by counting fundamental cells intersecting its boundary strip. The remainder of the $n$ particles is unlabelled, numbering $n_{\rm rem}$, with
$$
 0\le n_{\rm rem}/n\le C\big(K^2 u^{-1/4}\log u+K/L+1/K\big)=o(1/\log u). \tag{7}
$$
Only codes realized by a configuration are needed. For an upper bound, allow all possible injections of the labels into the ordered $n$-tuple. Dividing by $n!$ leaves exactly $1/n_{\rm rem}!$. Even integrating all remaining variables independently over the whole square costs only $\log(L^{2n_{\rm rem}}/n_{\rm rem}!)=o(n)$ by (7), with the empty convention. Thus there is no volume factor per labelled site other than $u^{-2}$ and the scaled volume to be estimated.

## 5. A total budget for the scaled slacks

Let $\mathcal E$ be the collection of all unordered unit index edges in the $I_j$, within individual squares. Put $\lambda_u=u^{-1/4}$ and
$$
 b_e(U)=d\cdot(U_{q+d}-U_q)+\lambda_u.
$$
For $e\in\mathcal E$ the corresponding physical distance is $r_e=|d+(U_{q+d}-U_q)/u|$. By exclusion and (6), the dot product is at least $-C u\tau^2\ge-\lambda_u/2$ for all sufficiently large $u$. Also $d\cdot(U_{q+d}-U_q)\le u(r_e-1)$. The two actual centres are Voronoi neighbours since $r_e<\sqrt2$. Indeed their closed diameter disk contains no third unit-separated point by the sum of squared distances to the endpoints. The midpoint is strictly closer to the two endpoints than to any other site.

At each labelled centre the true Voronoi polygon is good and $e_i\le C\tau$ by the inball estimate (7) of the companion note. For its six neighbours,
$$
 e_i\ \ge\ \frac{1-C\tau}{2\sqrt3}\sum_{j=1}^6(r_{ij}-1). \tag{8}
$$
To verify this coefficient, hold the normal directions fixed and start at the tangent hexagon. Its area is at least $a$. Increase the six supports linearly from $1/2$ to $r_{ij}/2$. Each area derivative with respect to a support is its side length, by the swept strip formula. Throughout, every side length is $1/\sqrt3+O(\tau)$, since the normals differ from the regular angles by $O(\tau)$ and all supports differ by $O(\tau)$ from $1/2$. More explicitly the vertices are solutions of consecutive two-line systems with determinants bounded away from zero. At the regular hexagon all other half-plane inequalities at each vertex are strict, so the combinatorics persists uniformly. Integrating proves (8).

Both endpoints pay for an edge of $\mathcal E$. Summing (8) and using $\sum e_i\le D$ gives
$$
 \sum_{e\in\mathcal E} b_e(U)
 \le (1+C\tau)\sqrt3\, uD+3n\lambda_u
 = n\left((1+C\tau)\frac32\alpha+3\lambda_u\right).
 \tag{9}
$$
For each fixed code now enlarge the scaled integration domain to the bounded polytope $\Omega$ defined solely by $|U_q|_\infty\le u$, $b_e(U)\ge\lambda_u/2$ and (9), with an absolute constant large enough. Every encoded sample belongs to it. The volume of a zero-measure polytope is of no concern. This enlargement avoids conditioning on a choice of frames or on unrecorded cells.

## 6. Averaging the pinned volumes

Give $U$ the uniform probability law on $\Omega$. The next argument uses **the same law for every tiling**. The log of the volume of the domain equals its differential entropy.

Take one of the six rotations $O$ of the triangular lattice by multiples of $\pi/3$, and one of the $k^2$ offsets modulo $k\mathcal L$. Tile in each $I_j$ by rhombi $p+O B_k$ with origins in that offset class, keeping only tiles wholly in $I_j$. Denote this tiling choice by $\sigma$ and the set of its retained tiles, over all squares, by $\mathcal B_\sigma$. Write $B_\sigma=|\mathcal B_\sigma|$. The sites in distinct tile interiors are disjoint and the boundary of each tile is outside every interior. Put $n_{\rm lab}=n-n_{\rm rem}$. Uniformly in $\sigma$,
$$
 0\le n_{\rm lab}-m_k B_\sigma
 \le C n (k/K+1/k),\qquad
 B_\sigma k^2/n=1+o(1/\log u). \tag{10}
$$
Indeed in each physical square the discarded boundary strip has width $O(k)$ and there are $O(1/k)$ boundary sites as a fraction of those in the tiling away from the strip. This follows also by counting full parallelograms of area $ak^2$, and $(k-1)^2$ interior sites per full tile. Use (7) and $k=\lceil(\log u)^2\rceil$ in the last assertion.

Condition on the variables outside all tile interiors, including all their rims. For a given tile $T=p+O B_k$ use any realization $U$ in that fiber as origin. Another realization $U'$ has relative displacements $\phi_q=O^t(U'_{p+Oq}-U_{p+Oq})$ vanishing on the boundary. In particular
$$
  d\cdot(\phi_{q+d}-\phi_q)\ge-b_{(p+Oq,p+O(q+d))}(U)
$$
by positivity of the new slack. Write $b_T(U)$ for the indicated vector of old slacks in reference edge order. Thus for every such origin the fiber volume is at most $\prod_{T\in\mathcal B_\sigma}|\mathcal P_k(b_T(U))|$. This uses only containment in a product and unit Jacobians. It does not require independence between tiles.

Precisely, let $H(y)$ be the section volume at a value $y$ of the conditioned coordinates. Their marginal has density $H(y)/|\Omega|$. Hence $\log|\Omega|$ equals the entropy of this marginal plus $\mathbb E\log H(y)$. The marginal entropy is bounded by the log volume of its containing box, by Jensen. All entropies are finite since the polytope is bounded with positive volume and its marginal density is bounded. We conclude that
$$
 \log|\Omega|\le 2(n_{\rm lab}-m_k B_\sigma)\log(2u)
        +\sum_{T\in\mathcal B_\sigma}\mathbb E F_k(b_T(U)).
 \tag{11}
$$
This is where pins that cost Lebesgue volume in a naive construction are handled by conditioning.

Average (11) over $\sigma$, and put $B=\sum_\sigma B_\sigma=6n(1+o(1/\log u))$. The first term is $o(n)$ by (10). For any single reference edge, as the offsets vary and the origins run over their classes, its image runs through an eligible oriented index edge **at most once per rotation**. A given oriented edge specifies the rotation uniquely, since the six rotations send $d$ to six distinct unit vectors. Then it specifies the origin and offset. Thus every unoriented edge appears at most twice in this count, over all choices. Since slacks are positive, (9) gives
$$
 \bar b=B^{-1}\sum_{\sigma,T}\mathbb E b_T(U)
 \ \le\ (\alpha/2+\epsilon_u)\mathbf1
 \quad\text{coordinatewise},
$$
where $\epsilon_u>0$ tends to zero uniformly under (5) for $L\ge u^3$. Indeed $2(3/2)/6=1/2$, and the $o(1/\log u)$ relative count error multiplies only $O(\log u)$. We may enlarge $\epsilon_u$ to be at least $\lambda_u$. By concavity of $F_k$, then (3),
$$
 \frac{\log|\Omega|}{n}
 \le o(1)+\frac B{6k^2 n} F_k(\bar b)
 \le s_k+2\log(\alpha/2+\epsilon_u)+o(1). \tag{12}
$$
The last logarithm is $O(\log u)$ in absolute value even at zero deficit, which justifies replacing the prefactors by their limits using (10).

## 7. Matching the constant and extracting density

Counting frames, unlabelled particles and rescalings as in Section 4, the log contribution for any retained $n$ is bounded by
$$
 n\left[u-2\log u+s_k+2\log(\alpha/2+\epsilon_u)+o(1)\right].
$$
The loss in replacing $n_{\rm lab}$ by $n$ in $-2n_{\rm lab}\log u$ is $o(n)$ by (7). Multiply by $a/A$ and use $an/A=1/(1+\alpha/u)$. The leading $u$ now contributes $u-\alpha+o(1)$ and all remaining errors are uniform since $(\log u)^2/u\to0$. Finally
$$
 2\log(\alpha/2+\epsilon_u)-\alpha\le-2+2\epsilon_u
$$
by $\log x\le x-1$. Summing over sectors has negligible log cost per unit area. Taking $L\to\infty$ first therefore gives
$$
 a\,p(e^u)-u+2\log u\le s_{\lceil(\log u)^2\rceil}-2+o(1). \tag{13}
$$
Every sufficiently large integer occurs as this index for some $u$ going to infinity. Take a subsequence realizing $\liminf s_k$ on the right of (13) and compare with (4). Thus $\limsup s_k\le\liminf s_k$, proving the existence of $s_\triangle$ and (1). No limiting crystalline measure has been assumed.

Let $P(u)=p(e^u)$. For any $u'$ Jensen in a square with fixed exterior gives
$\log Z_L^\xi(e^{u'})-\log Z_L^\xi(e^u)\ge (u'-u)\mathbb E^\xi_u N$.
Average over the exterior of the Gibbs state at $u$, divide by $L^2$ and pass to the limit by the uniform pressure comparison with free squares. This proves $P(u')-P(u)\ge(u'-u)\rho$.
For fixed $0<d<1$ use $u'=(1\pm d)u$ in this subgradient inequality and insert (1),
$$
 \frac{2\log(1+d)}{d}+o(1)
 \le u(1-a\rho)
 \le\frac{-2\log(1-d)}{d}+o(1).
$$
Send $u$ to infinity and then $d$ to zero. This yields the first part of (2), uniformly in the state. Since $p(e^u)/u\to1/a$ and $\rho\to1/a$, elementary algebra gives the second.

For the geometry of typical samples see [Theorems 2 and 3](proof.md). The expected free-area coefficient is classical. The proposed contribution here is its derivation for the unrestricted thermodynamic gas with an explicit convergent entropy sequence. See [scope and literature](sources.md) and [quantitative remainders and canonical entropy](rates.md).
