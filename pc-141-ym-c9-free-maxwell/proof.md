# Local Maxwell fluctuations at the center of a growing free SU(3) Wilson cube

[PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) · [YM-C9](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C9/) · Partial result

## 1. Statement and scope

Take $N$ sites in each direction, with coordinates $[-l,l]$ for $N=2l+1$ and $[-l,l+1]$ for $N=2l+2$. Use product probability Haar measure on positive links with values in $SU(3)$, inverse values on reverse links and products in path order. Only complete elementary squares have weights. Count each once. Write

$$
 h(U)=3-\operatorname{ReTr} U=\tfrac12 |I-U|^2,\qquad H_A=\sum_{p\in A}h(U_p),\qquad
 d\mu=Z^{-1}e^{-bH}\,dU ,
$$

where $H$ uses all squares, $|\cdot|$ is Frobenius norm and $b=\beta_W/3$. Use the face $p=(x,ij)$ based at $x$, going in directions $i,j,-i,-j$ with $i<j$. Set $f_N=\mathbb E\operatorname{ReTr} U_{12}(0)/3$. All constants below are independent of $N,b$ unless a dependence is indicated.

**Theorem.** There are absolute $C_*,C<\infty$ such that for all sufficiently large $N$ of either parity and every $b\ge C_*N^3$, with $L=\min(N,b^{1/4})$,

$$
 \left|b(1-f_N)-\frac23\right|\le C L^{-1}\log^2(2L).                    \tag{1}
$$

There is also convergence in law. Let $g_x$ be transport from zero along the ordered coordinate paths, with negative steps when needed. For any fixed finite list of faces use a common frame and a trace-orthonormal basis $B_a$ of traceless Hermitian matrices, $1\le a\le8$. Put

$$
 J(U)=\left(\frac{U-U^\dagger}{2i}\right)_0,\qquad
 F_{p,a}=\sqrt b\,\operatorname{Tr}\big(B_a g_x J(U_p)g_x^\dagger\big),
$$

where the subscript removes trace. As $N\to\infty$ in the stated range these fields converge jointly to eight independent copies of the real centered Gaussian field of covariance $d\Delta^{-1}d^*$ on faces of $\mathbb Z^4$. Here $d$ is the lattice exterior derivative, $d^*$ its counting adjoint and $\Delta=dd^*+d^*d$. For each fixed pair, the covariance error is $O(L^{-1}\log^2(2L))$. In particular $b(1-\operatorname{ReTr}U_{12}(0)/3)$ converges in law to $\chi_8^2/12$.

This treats an individual prescribed central plaquette. For a periodic side $M\to\infty$ the scaled difference $b|f_N-p_M|$ tends to zero in this regime, by combining (1) with [He, equation (1)](https://github.com/Greyyy-HJC/PC-141-C9/blob/67fac64ca279b6f466b836b0f7400dc928136274/proof.md) for the periodic mean $p_M$. The free-cube theorem below is self-contained. The periodic comparison invokes that separate estimate.

YM-C9 asks for the thermodynamic limit at each sufficiently large **fixed** $b$. The condition $b\ge C_* N^3$ leaves this open. Neither a mass gap nor the continuum limit is addressed. The new steps are a surface cost for forcing local action in a free cube, a local regularity estimate using simultaneous Haar variations, and removal of the smooth remainder by a transverse average on one actual symmetry plane. The allowed window includes $b$ a sufficiently large constant times $N^3$, where even the scale $N^4/b$ of a total-action estimate grows. The constants are existence bounds.

## 2. An action estimate with a surface term

We first prove, with absolute $\alpha>0$,

$$
 \log\mathbb E_{\rm free}\exp(\alpha b H_A)\le C(|A|+N^3)
             \quad(1\le b\le N^5)                                      \tag{2}
$$

for **any** subset of faces. We also use
$\log\mathbb E_{\rm free}\exp(bH/2)\le C N^4$ for all $b\ge1$.

Throughout, a free cube has at least three sites per side. Write $z(b)=\int e^{-bh(U)}\,dU$. Local smooth coordinates at the identity and compactness give $z(b)\asymp b^{-4}$ for $b\ge1/2$, and a ball of radius $b^{-1/2}$ has Haar mass at least $c b^{-4}$ for $b\ge1$. Indeed the dimension is eight, Haar density in such coordinates is smooth and strictly positive, and the norm distance is comparable to coordinate length near zero.

For a free box with $V$ sites and $E$ links put $k=E-V+1$. A tree gauge leaves product Haar on the other $k$ links before weighting, by conditioning on tree links and translating both ends. Restrict these $k$ links to the preceding ball for a lower bound. Each face costs $O(1)$ in the exponent. For the upper bound take a tree comprising all links along the first axis and a recursive tree on its initial slice. For every transverse link above that slice retain the face joining it to its predecessor in the first direction. Integrating down from the last slice gives $z(b)$ per such link. Repeat on the initial slice. Thus for $b\ge1$,

$$
 e^{-CV}b^{-4k}\le Z_{\rm free}(b)\le z(b)^k .
$$

The upper bound holds also at $b/2$. Taking the ratio proves the total-action assertion.

On the periodic torus of side $2N$ and volume $V_T$, the total-action ratio $Z_T(b/2)/Z_T(b)$ is at most $e^{CV_T}$ in the range of (2). Indeed use the free upper bound by dropping all wrap faces. For the lower bound use the same tree and constrain the extra $4(2N)^3$ wrap links as well. The extra logarithmic cost is $O(N^3\log(2b))=O(V_T)$.

We claim on this torus, for every face set $D$,

$$
 \mathbb E_T \exp(b H_D/8)\le e^{C |D|}.                               \tag{3}
$$

Mark one incident unit four-cell for each selected face, ignoring repeated marks. A marked cell carries the factor $\exp(b H_{\rm cell}/8)$ with all its two-faces. All cells marked gives $\exp(bH/2)$ since each face lies in four cells. Divide the factor per mark by the $V_T$-th root of this last expectation. Every normalized marked expectation is at most one. To see this, reflect between cell layers through a site plane and its opposite. Condition on all links lying within the two planes. The two halves have the same conditional weight by reflection and factorize, with plane-only weights common. A cell touching a plane uses only its own half and the fixed data. Cauchy–Schwarz bounds the marked expectation by the geometric mean of the two copied patterns. Among maximizers take one with fewest unlike neighboring cell pairs. For a cut through any unlike pair, both copied patterns are maximizers, and the mean of their disagreement counts is strictly smaller. Indeed both cut interfaces lose all disagreements, and the other counts average to the original interior count. Thus a maximum is constant. Undo the normalization and use $h\ge0$ to obtain (3).

### Matching the boundary fields

Tile the torus with $m=16$ disjoint $N$-site cubes, reversing the local coordinate in the second half of each axis. Across a seam, endpoints then have identical local coordinates. There are $4m=64$ packets of $N^3$ seam links, each packet joining one pair of opposite facets in neighboring tiles at one interface. The two interfaces along an axis have distinct packets. For each packet use the seam plaquettes along a transverse spanning tree of that facet. A leaf integration over a single seam link yields $z(b)$ whatever the internal fields. The tree edges stay inside the facet and use no transverse seam links. Dropping other seam factors gives

$$
 Z_T(b)\le Z_{\rm free}(b)^m z(b)^{4m(N^3-1)}.                         \tag{4}
$$

Let $B$ be all free faces contained in boundary facets. Partition configurations into bins $j$ with the following properties. After a measurable choice of vertex frames, every oriented tangential boundary link in any two configurations in the same bin differs by at most $C/\sqrt b$. Furthermore, for any fixed $\eta>0$,

$$
 \sum_{j\ {\rm occupied}} \sup_{U\in j} e^{-\eta b H_B(U)}
       \ \le\ \exp(C_\eta N^3).                                        \tag{5}
$$

Here and below a bin is occupied if nonempty. To construct them, use the eight disjoint relative facet interiors (the other three coordinates strictly internal). In each, choose one longitudinal direction and set its links to identity by transport down each line. This frame choice is independent across the eight interiors. Give every remaining boundary vertex the identity frame. For the gauged boundary links quantize each real matrix coordinate by its integer floor after multiplication by $\sqrt b$. Links outside the interior grids, and initial transverse links on their starting slices, number only $O(N^2)$. Their full labels have together at most $\exp(C N^2\log(2b))$ choices.

For every subsequent transverse link record the change $v\in\mathbb Z^{18}$ of this label from its preceding link. These two links differ in norm by $\sqrt{2h(U_q)}$ on the intervening face, by the longitudinal gauge. Thus $|v|^2\le C(1+b h(U_q))$, using distinct faces. These labels reconstruct the rounded arrays. For every configuration in a given bin the summand in (5) is at most $\exp(C_\eta N^3-c\eta\sum |v|^2)$. Summing the discrete Gaussian factors proves (5), since $b\le N^5$.

Set $\alpha=1/16$, and mark on the torus the copies of $A$ and $B$ in all tiles. The expectation of $\exp(\alpha b\sum_{\rm tiles}(H_A+H_B))$ is at most $\exp(C(|A|+N^3))$ by (3), allowing double counting. For a lower bound restrict all tiles to the same bin. Conditional on their internal links, use their chosen frames also at the seam endpoints and restrict each transformed seam link to the ball of radius $b^{-1/2}$ about the identity. Haar measure is unchanged in this conditional integral. Every seam square with two internal links now has two matching tangential links within $C/\sqrt b$ and two near-identity links. A square crossing two seams has four near-identity links. Reversal of a coordinate reverses the link in both matching copies when it is tangential. The total seam weight is at least $\exp(-C N^3)$.

For $w_j=\mathbb E_{\rm free}[\mathbf1_j e^{\alpha b(H_A+H_B)}]$ the lower bound on the marked expectation is therefore

$$
 \frac{Z_{\rm free}(b)^m}{Z_T(b)}
 \exp(-C N^3)b^{-4\cdot4m N^3}\sum_j w_j^m
 \ \ge\ \exp(-C' N^3)b^{-16m}\sum_j w_j^m .
$$

The last step uses (4). The power left over is one lost link per packet, independent of $N$. Consequently $\sum_j w_j^m\le\exp(C(|A|+N^3))$. Apply Hölder to
$\mathbb E_{\rm free}e^{\alpha b H_A}\le\sum_j w_j\sup_{U\in j} e^{-\alpha b H_B(U)}$
using (5) with $\eta=\alpha m/(m-1)$. This proves (2).

### Interior consequence

Take $R=\lfloor a L\rfloor$ with a small fixed $a<1/8$, and write $D_p=|I-U_p|$ and $Q_R=[-R,R]^4$. Given a sufficiently small $\delta>0$ we can choose $a$ and then $C_*$ so that, except on an event of probability at most $\exp(-cR^4)$,

$$
 \left(\sum_{p\subset Q_R}D_p^2\right)^{1/2}
 \le K_a R^2/\sqrt b,\qquad
 \left(\sum_{p\subset Q_R}D_p^2\right)^{1/2}\le\delta .                 \tag{6}
$$

Indeed for $b\le N^5$ choose $C_*$ so $N^3\le R^4$ for all large $N$. This follows from $L^4=\min(N^4,b)$. The right side of (2) is $O(R^4)$ with constant independent of $a$. Markov's inequality gives the first bound with absolute $K$ and $K R^2/\sqrt b\le K a^2$. Above $N^5$ use the total-action bound to get $K N^2/\sqrt b\le K N^{-1/2}$ and $N^2\le C_a R^2$. This proves both estimates. For every fixed $q\ge1$ one also has

$$
 \big\| \sqrt b\,\max_{p\subset Q_R} D_p\big\|_{L^q(\mu)}\le C_{a,q}R^2 .    \tag{7}
$$

This follows by integrating the same exponential tail beyond its threshold. It covers arbitrarily large $b$, including when $b$ grows faster than exponentially in $N$.

## 3. A joint bound on the Haar derivatives

Fix any rooted tree containing all vertices of interest. Write $g_x$ for its transports and use one basis matrix $B_a=B$ at a time. For real coefficients $u_e$ on positive links $e=(x,y)$ define the vector field

$$
 V(u)U_e=i u_e B_x U_e,\qquad B_x=g_x^\dagger B g_x,\qquad
 Z(u)=\sqrt b\,V(u)H=\sum_e u_e Z_e .
$$

If the path to $x$ uses $e$, it is a backward tree step, so $B_x U_e=U_e B_y$ and the action on this link is right multiplication with coefficient independent of the link. In the other case left multiplication has this independence. Thus the field has zero product Haar divergence. On the tree,
$V(u)g_x=i\Phi_x B g_x$ with $\Phi_x$ the signed sum of the $u$'s on the path, as follows inductively also for backward steps. Consequently $V(u) B_x=0$. These facts underlie the tree variations in [the earlier enclosure proof, Lemma 3.2](https://github.com/xiaohuang-6/pc-141-ym-c9-free-cube-enclosures/blob/b645fa87fd7946c94a5637f956e2c5b03f87f25b/proof.md).

Twice differentiating the four factors in each face now gives
$|V(u)^2 H|\le C\sum_p(\sum_{e\subset\partial p}|u_e|)^2\le C'\|u\|_2^2$.
Each link meets at most six squares. Integration by parts gives for smooth $Y$

$$
 \mathbb E[Z(u)Y]=b^{-1/2}\mathbb E[V(u)Y],\qquad
 \mathbb E e^{tZ(u)}\le e^{Ct^2\|u\|_2^2}.                              \tag{8}
$$

Indeed the derivative of the moment generating function is $t\mathbb E[V(u)^2H\,e^{tZ(u)}]$. Integrate for positive $t$ and use $-u$ for negative $t$. All these are finite-volume identities. In particular $\|Z(u)\|_{L^2}\le C\|u\|_2$ with no independence requirement on the scores.

### Local equations

On a coordinate cube about a root $y$ use the tree taking coordinates in increasing order from $y$. Extend the tree arbitrarily outside. Use the corresponding frame throughout the patch and write $F$ for one color. Suppose all relevant paths and cells are within distance $A r$ of $y$ in maximum norm, with all faces in that cube having $D_p\le m_0$. Constants here may depend on the fixed $A$. With forward differences in $d$ and with a one-cell margin,

$$
 |dF|+|d^*F-Z|\le C\sqrt b\,r\,m_0^2                                   \tag{9}
$$

componentwise, where $Z$ denotes the edge array. Here is a direct verification, adapting the transported equations of [He, §4](https://github.com/Greyyy-HJC/PC-141-C9/blob/67fac64ca279b6f466b836b0f7400dc928136274/proof.md).

* An edge in the chosen frame satisfies $|g_x U_e g_{x+e_i}^\dagger-I|\le C r m_0$. Commute the appended step across the later coordinate segments, with at most $C r$ adjacent exchanges, each bounded by a face defect. Inverse steps give the same bound. The path stays in the coordinate box.
* On one three-cell, first choose frames from its lowest corner by the same ordered paths restricted to the cell. In these frames the links differ from the identity by $O(m_0)$. Linearizing the face products costs $O(m_0^2)$ and the alternating sum of linear terms is zero by edge cancellation. Passing back to the patch frame costs $O(r m_0^2)$ per face for the unscaled $J$. Indeed each cell path has bounded length and its product in the patch frame is within $C r m_0$ of identity, while $|J|\le D$. This use of a separate cell frame avoids an $r^2$ loss in (9).
* A derivative of $h$ on an incident square gives its signed $J$ component at the insertion corner, since $-\operatorname{ReTr}(iBU)=\operatorname{Tr}(B J(U))$. The negative traversal inserts at the other end of the reversed factor with a minus sign. Moving from that corner to the base costs $O(r m_0^2)$ by the same transport estimate. Summing with oriented incidences gives the second part of (9). At interior edges the full star is present.

## 4. Finite-range smoothing

Use counting norms for cochains. On the infinite lattice the Hodge Laplacian acts diagonally in the form slots with scalar multiplier $\lambda=\sum_{j=1}^4 4\sin^2(k_j/2)$, by anticommutation of wedge and contraction. Use normalized Fourier measure. We use the filters of [He, §5](https://github.com/Greyyy-HJC/PC-141-C9/blob/67fac64ca279b6f466b836b0f7400dc928136274/proof.md) with the accumulated inverse

$$
 \cos\theta=1-\lambda/8,\qquad
 P_r=\left(\frac{\sin(r\theta/2)}{r\sin(\theta/2)}\right)^8,\qquad
 Q_r=\frac{1-P_r}{\lambda},\quad r=1,2,4,\ldots .
$$

Use continuous extensions. Both are polynomials in $\lambda$ of degree at most $4(r-1)$ by the cosine multiple-angle identity. Their kernels have range at most $4r$ in graph distance. For kernels applied to a point mass, with $\nabla$ any first difference,

$$
 \|P_r\|_2\le C r^{-2},\quad \|\nabla P_r\|_1\le C/r,\quad
 \|\nabla Q_r\|_1\le C r,\quad \|\nabla Q_r\|_2\le C.                   \tag{10}
$$

In fact $0\le P_r\le\min(1,C(r|k|)^{-8})$ on $[-\pi,\pi]^4$, since $\lambda\asymp |k|^2$. Plancherel gives the first bound and $\|\nabla P_r\|_2\le C r^{-3}$. For the last bound integrate $C/\lambda$, finite in dimension four. For $(P_s-P_{2s})/\lambda$, the squared first-difference norm is at most the integral of $C\min(1,(s|k|)^{-16})/\lambda$, hence $O(s^{-2})$. Its range is $O(s)$. Cauchy–Schwarz over the support gives first-difference $\ell^1$ cost $O(s)$. Sum over dyadic $s<r$ from $P_1=1$, and use the same support argument for $\nabla P_r$. Also $\int P_r\le C r^{-4}$.

Define $u_{p,r}=d^* Q_r\mathbf1_p$ where $\mathbf1_p$ is unit mass in the indicated face slot. For each color the exact decomposition $I=P_r+Q_r(dd^*+d^*d)$ and (9) give

$$
 F_p=(P_r F)_p+ Z(u_{p,r}) + O(\sqrt b\, r^2 m_0^2).                  \tag{11}
$$

All terms are local. We will work in patches extending at least $10r$ around the evaluation point with the root at maximum-norm distance at most $2r$ from it, so the required cells, stars and coordinate paths fit. Only those local rows of the infinite-lattice identity are used, extending the arrays outside arbitrarily. When the tree is fixed the same formula holds simultaneously at every such point. The score term has uniformly bounded moments by (8) and (10).

## 5. From small action to control of each face

We show that, except on an event of probability at most $C R^{-100}$,

$$
 \max_{p\subset Q_{\lfloor R/2\rfloor}} \sqrt b\,D_p\le C\sqrt{\log(2R)}. \tag{12}
$$

The choice of constants in this step matters. First require the scores in (11) to be at most $C_0\sqrt{\log(2R)}$ in absolute value for each face based in $Q_R$, using a tree rooted at its base, for every admissible dyadic radius through $R$ and all colors. There are $O(R^4\log(2R))$ tests. By (8) and (10), a sufficiently large absolute $C_0$ gives the required probability bound. In particular choosing the radius and the point after seeing the configuration is legitimate.

Intersect with (6). For $p=(x,ij)$ in $Q_R$ put $d_p=R+1-|x|_\infty$. Maximize $d_p^2 D_p$, obtaining a depth $d_0$ and defect $m$. We may assume $m>0$. For $d_0\le 100$ the maximum is bounded by $10^4 K_a R^2/\sqrt b$ by (6). Otherwise take the largest dyadic $r$ not exceeding

$$
                 \min(d_0/100,\ \kappa/\sqrt m).
$$

Here $\kappa>0$ is a small absolute number and we require $\delta\le\kappa^2$ so this is possible. All faces needed within $10r$ have depth at least $d_0/2$ and defect at most $4m$. Near identity $|J(U)|\ge |I-U|/2$ by linearization on $SU(3)$ and we take $\delta$ below that threshold. Applying (11) in eight colors at the maximizing face and bounding the smooth term by (10) and Cauchy–Schwarz gives, with absolute $C_1$,

$$
 m\le C_1\left(\frac{(\sum_{Q_R} D_p^2)^{1/2}}{r^2}
          +\frac{\sqrt{\log(2R)}}{\sqrt b}+ r^2 m^2\right).               \tag{13}
$$

Choose $\kappa$ so $C_1\kappa^2\le1/4$. If the second scale controls the radius, the first term including its constant is at most $4 C_1\delta m/\kappa^2$. Choose $\delta$ so this is at most $m/4$, before fixing $a$ and $C_*$ in (6). If the depth controls the radius, the first term is at most $C K_a R^2/(d_0^2\sqrt b)$. In either case $m d_0^2\le C_a R^2\sqrt{\log(2R)}/\sqrt b$. On the half cube this proves (12). From (7), Hölder's inequality also gives the corresponding fourth-moment bound $C\log^2(2R)$ for the fourth power of the scaled maximum there.

## 6. Removing the smooth remainder

From here on the tree is rooted at zero. Fix a slot $ij$ and a color. Let $T_s$ consist of faces in this slot based at $x_i=x_j=0$, with **both** remaining coordinates between $-s$ and $s$. Let $h_s$ be their uniform probability vector. We need the estimate

$$
 \|\langle h_s,F\rangle\|_{L^2}\le\|h_s\|_2=(2s+1)^{-1}.                \tag{14}
$$

For completeness, use the diagonal reflection of [Titov, §1](https://github.com/DTitovAI/physics-commons-research/blob/4f8ba07db058fecd6315778267deb988b3553b42/pc-141-ym-c9-central-plaquette/1-cuts.md). Swap $i,j$ and condition on links within the fixed plane. Exactly the $ij$ squares with equal base coordinates in directions $i,j$ have vertices strictly on both sides. Each has paths $X,Y$ between the two diagonal vertices, starting in directions $i$ and $j$ respectively. Its weight is $e^{-b|X-Y|^2/2}$, the inner product of the normalized real Gaussian functions proportional to $e^{-b|z-X|^2}$ and $e^{-b|z-Y|^2}$ on $\mathbb R^{18}$. Other faces are fixed or come in reflected pairs. For the selected crossings, rotate the first arguments by $e^{iu h_s(p) B_x/\sqrt b}$ on the left and the second by the corresponding rotations with parameter $v$. All $g_x$ here are in the fixed plane. Dividing the modified integral by the original one gives a positive kernel in $(u,v)$, by pairing the two copies of the integrated tensor of features and then integrating the fixed data. This works even with shared links. Cyclicity reduces each exponent to a function of $u-v$.

The mixed derivative at zero is nonnegative by taking the squared difference quotient in this kernel. It is

$$
 \mathbb E\left[\sum_p h_s(p)^2\operatorname{ReTr}(B_x^2 U_p)
                       -\langle h_s,F\rangle^2\right].
$$

The trace term is bounded above by one per unit squared coefficient. This proves (14) for either parity of the cube. The use of a plane in the *actual* free cube is essential.

Take dyadic $r\asymp R^{3/4}$ and $s=\lfloor r^{2/3}\rfloor$. For any fixed face $p$ and all faces of $T_s$ in its slot, the error of (11) is bounded in $L^2$ by $C r^2\log(2R)/\sqrt b$. Indeed the local maximum in (9) can be taken over the half cube and its scaled fourth moment was bounded after (13). In that bound the good event contributes at most $C\log^2(2R)$ and (7) with $q=8$ bounds the rest by $C R^8 R^{-50}$. The average score on $T_s$ has $L^2$ norm $O(\sqrt{\log(2s)}/s)$ by (8), since

$$
 \|d^*Q_r h_s\|_2^2
   \le \int\frac{|\widehat h_s(k)|^2}{\lambda(k)}\,dk
   \le C\,\frac{\log(2s)}{s^2}.                                         \tag{15}
$$

For the last inequality integrate first in the $i,j$ frequencies. This gives at most $C\log(C/|k_\perp|)$ in the two remaining frequencies. Inside $|k_\perp|\le1/s$ use $|\widehat h_s|\le1$ and integrate this logarithm. Outside use Plancherel and $\|h_s\|_2^2=(2s+1)^{-2}$. Thus the possible growth of the inverse at zero frequency has been included.

The smooth part at any fixed base differs from its $T_s$ average in $L^2$ by at most

$$
 C_p\sqrt{\log(2R)}\left(\frac1r+\frac{s^2}{r^2}\right).              \tag{16}
$$

For the displacement to zero use (10). For the symmetric average pair each $x$ with $-x$. Any second difference of the $P_r$ kernel has $\ell^1$ norm at most $C r^{-2}$ by the same Fourier bound as in (10), with $\ell^2$ norm $O(r^{-4})$. A centered second difference at displacement $x$ is bounded in $\ell^1$ by $C|x|_1^2/r^2$, by writing the product of a forward and a backward displacement difference and telescoping each. Use (12) and its fourth-moment consequence on the common support. This proves (16) and avoids assuming any translation symmetry of $\mu$.

By averaging (11) and using (14)–(16), the smooth contribution at each fixed face is $O_{L^2}(R^{-1/2}\log(2R))$. The local error obeys the same bound since $\sqrt b\ge L^2$. With the common tree, write $Z_{p,a}=Z^a(u_{p,r})$, displaying the color on the right. We have proved

$$
 F_{p,a}=Z_{p,a}+E_{p,a},\qquad
 \|E_{p,a}\|_{L^2}\le C_p R^{-1/2}\log(2R).                            \tag{17}
$$

## 7. Covariance and joint law

Let $K=d\Delta^{-1} d^*$ on faces, with the Fourier multiplier defined almost everywhere. This is the orthogonal projection onto the exact part at each nonzero frequency. The integrals below use only bounded multipliers for $K$.

For fixed $p,q$ and colors $a,c$, the following derivative estimate holds in $L^1$,

$$
 b^{-1/2} V^a(u_{p,r}) F_{q,c}
 =\delta_{ac}(d u_{p,r})_q+O_{L^1}\big(C_{p,q}\sqrt{\log(2R)}/\sqrt b\big). \tag{18}
$$

To check it, differentiate the transported face product. On the fixed paths and edges to $q$ every link in the common frame differs from identity by at most a fixed multiple of the largest defect there, by the exchange argument. Inserting $iB_a$ into the direct link derivatives at identity gives $d_{qe}B_a$ after applying the differential of $J$ and then $\delta_{ac}d_{qe}$ in component $c$. The coefficients $u_{p,r}$ are bounded by (10). The derivative of the path gives the commutator with $i\Phi_x B_a$ at the base $x$ of $q$, of size at most $C_q D_q$ after removing $\sqrt b$. These are finite products of bounded factors, so the errors are bounded in mean as stated using (12) and (7).

By (8) and (18), the mixed second moment $\mathbb E Z_{p,a} F_{q,c}$ equals $\delta_{ac} K_{qp}$ up to $O_{p,q}(r^{-4}+\sqrt{\log(2R)}/\sqrt b)$, since $d Q_r d^*=K(1-P_r)$ and $\int P_r=O(r^{-4})$. To improve the covariance error beyond (17), compute the score covariance as well. For one color and $u=u_{p,r},v=u_{q,r}$,

$$
 \mathbb E Z^a(u) Z^a(v)=\mathbb E[V^a(u)V^a(v)H]
  =\langle d u,d v\rangle + O_{p,q}(r\sqrt{\log(2R)}/\sqrt b).            \tag{19}
$$

The first equality is (8). For the second, the first variation leaves every generator of the second unchanged, as in §3. Evaluate the resulting insertions in the common frame, using the same $B_a$ at every vertex. Replacing every transported link by identity gives the Hessian of $h(\exp(i(t(du)_w+s(dv)_w)B_a))$ at zero on face $w$, hence $(du)_w(dv)_w$. The error on that face is bounded by

$$
 C r\max_{Q_{\lfloor R/2\rfloor}}D\,
 \left(\sum_{e\subset\partial w}|u_e|\right)
 \left(\sum_{e\subset\partial w}|v_e|\right).
$$

Indeed every path involved has length $O(r)$, each changed link costs $O(r\max D)$, and each differentiated term has four link factors. Sum using the bounded incidences, Cauchy–Schwarz and (10). This proves (19). Its main term is the $pq$ entry of $K(1-P_r)^2$, within $O(r^{-4})$ of $K_{pq}$.

All means are zero by simultaneous conjugation. Mixed second moments for different colors vanish by the same symmetry. For detail, an invariant real bilinear form on traceless Hermitian matrices corresponds via the trace pairing to an operator commuting with conjugation. Its complexification is scalar by irreducibility of the adjoint action on $\mathfrak{sl}_3(\mathbb C)$ (an invariant subspace is an ideal by differentiation). This applies to the score too since (before projection to one color) it is a sum of transported corner fields.

Expand $\mathbb E F_{p,a} F_{q,c}$ as the two mixed score-field moments minus the score-score moment plus $\mathbb E E_{p,a} E_{q,c}$. Equations (17)–(19) give

$$
 \mathbb E F_{p,a} F_{q,c}
   = \delta_{ac} K_{pq} + O_{p,q}(R^{-1}\log^2(2R)).                     \tag{20}
$$

For a finite real vector $t$ indexed by the selected components, put $Y_\tau=\exp(i\tau t\cdot F)$ and $\varphi(\tau)=\mathbb E Y_\tau$. Let $\Sigma$ be the indicated restriction of $K$ with the color identity. By (17), (8) and (18), uniformly for $0\le\tau\le1$,

$$
 \varphi'(\tau)=-\tau(t^\top\Sigma t)\varphi(\tau)
                      + O_t(R^{-1/2}\log(2R)).
$$

The bounded multiplier $Y_\tau$ only needs the $L^1$ error in (18). Integration from $\varphi(0)=1$ proves convergence of characteristic functions, including for singular covariance matrices.

Finally the $ij$ diagonal of the projection has symbol $(\lambda_i+\lambda_j)/\lambda$ where $\lambda_i=4\sin^2(k_i/2)$. Symmetry gives $K_{pp}=1/2$. Near identity, diagonalizing a small traceless Hermitian logarithm gives
$|J(U)|^2=|I-U|^2+O(|I-U|^4)$, and compactness extends the error bound to the group. Thus at $p=(0,12)$,

$$
 b(1-\operatorname{ReTr}U_p/3)=\tfrac16\sum_a F_{p,a}^2
                          + O_{L^1}(\log^2(2R)/b).
$$

Use the fourth moment after (13). Equation (20) yields $8/(6\cdot2)=2/3$ and (1). The joint law gives the stated chi-square limit. The surface term entered at (6). With $b$ fixed and $N$ unbounded, (2) cannot ensure that small-action event on the required inner scale.
