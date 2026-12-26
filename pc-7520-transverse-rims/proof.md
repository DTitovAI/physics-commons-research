# Helicity from return arcs with a transverse rim condition

## 1. Statement and scope

Let $M$ be a closed oriented smooth three-manifold with smooth positive volume $\mu$. Let $X,Y$ be smooth with $i_X\mu=d\alpha$, $i_Y\mu=d\eta$. A volume- and orientation-preserving homeomorphism $h$ conjugates the flows with time unchanged. Write $R=\{X\ne0\}$. In small oriented flow charts with volume $dt\,du_1\,du_2$ the map has the form
$$
(t,u)\mapsto(t+\tau(u),k(u)).
$$
Here $k$ is an orientation- and area-preserving planar homeomorphism onto its image, by time conjugacy, orientation and comparison of volumes of short columns. Shrink both charts when necessary.

**Theorem.** Suppose at each point of $R$ the transverse map is locally Hölder with exponent $a>1/2$, or is locally Hölder with exponent $a>0$ and its inverse locally Hölder with exponent $c>0$ satisfying
$$
                         2a(1+c)>1. \tag{1}
$$
Then $\int\alpha\wedge d\alpha=\int\eta\wedge d\eta$. Exponents and constants may vary locally. In particular equal two-sided exponents greater than $(\sqrt3-1)/2$ suffice. There is no condition on the time shift beyond continuity, no modulus at the rest set and no size, shape or nondegeneracy restriction on that set.

We prove a stronger sufficient condition in §§2–6. It suffices to exhaust the moving region in measure by saturations of finite families of separated cuts satisfying (2) below. No regularity on the arcs between them is required of $h$. We have no proof for arbitrary continuous transverse maps. The fixed-point-free case already follows without such estimates from Edtmair and Seyfaddini [1, Theorem 1.3]. Their Remark 1.7(3) describes the difficulty with zeros.

## 2. Cuts and angular lifts

In the source take concentric open round discs $D\Subset W$ in an oriented transverse chart, with $k$ defined on a larger disc. Write planar points as complex numbers. On distinct pairs in $\overline W$ choose a continuous real lift $b(u,v)$ in turns of the direction of $(k(u)-k(v))/(u-v)$. It exists since the two direction maps have the same degree on the generator of the ordered configuration space of two disk points. Indeed projection to the second point has punctured disk fibers and a small positive circle maps to a positive Jordan curve around the image point. The lift is symmetric by connectedness and interchanging twice. We require
$$
                  \int_{D\times(W\setminus D)} |b(u,v)|\,du\,dv<\infty. \tag{2}
$$
Different choices differ by an integer. Only the behavior across the rim matters.

Take finitely many disjoint closed ambient flow boxes, with one or more pairs of discs in each, in disjoint smaller time slabs. Take $D$ small enough that the straight segments from $k(p)$ to all of $k(\overline D)$ lie inside $k(W)$ for some center $p\in D$, for instance the center of $D$ when $D$ is sufficiently small. Cuts are the $D$ at the centers of their respective time slabs, locally denoted time zero. We allow a preliminary change of $h$ to an oriented orbit equivalence $g$ mapping the smaller slabs on $W$ to level slabs by $(t,u)\mapsto(t,k(u))$ in recentered charts. Indeed take $\tau$ zero at the center by translating time and make its oscillation small compared with the available time. Replace $t+\tau(u)$ by $t+(1-\chi(t)\psi(u))\tau(u)$ with product cutoff one on the common interior region containing the smaller slabs and zero near the ambient boundary. With $\|\chi'\|_\infty\|\tau\|_\infty<1$ the change is increasing on each fiber and agrees with $h$ outside. This auxiliary map need not preserve time or volume. It preserves the order along each orbit and acts on cuts by $k$. The two saturations still correspond under the original $h$.

By exhaustion we mean finite families whose saturations $B_n$ satisfy $\mu(R\setminus B_n)\to0$. They need not be nested. To construct them under the local hypotheses, cover $R$ by countably many coordinate rectangles compactly contained in paired charts. Up to arbitrarily small volume loss take finitely many disjoint closed product blocks subordinate to these rectangles. Indeed process a finite subcover of a compact set of almost full moving volume, at each stage filling the open remainder of the current rectangle outside the previous closed blocks with finitely many slightly shrunken grid rectangles to within a prescribed small error. Subdivide transversely as finely as necessary at fixed heights, leaving arbitrarily small margins, to achieve the shift bound. Flatten the time shift **once per block** on a central time interval over a transverse rectangle occupying at least three quarters of its base. Within that rectangle use a finite disjoint packing of small closed round cuts covering more than half the block base in total. Such a packing exists by the Vitali covering theorem since every center admits arbitrarily small cuts with a suitable larger $W$ still in the rectangle. For example first choose $W$ and then shrink the cut until its image lies in a round subdisk of $k(W)$ centered at the image center. The larger sets $W$ may overlap transversely. Place their slabs on distinct levels with disjoint short closed time intervals **after** the common flattening. There is now no constraint on how short they are. By taking a sufficiently full packing in an inner rectangle occupying arbitrarily close to the full base area, the cut orbits within the block sweep out all but arbitrarily little of it. This gives the required finite families.

## 3. Linking kernel and a finite-family identity

Use a Riemannian linking double form $L$ on $M$ as in Kotschick and Vogel [2, Proposition 1]. It is smooth off the diagonal, bounded by $C\,d(x,y)^{-2}$ there, and integrates to oriented linking on disjoint real null-homologous one-cycles. The last property extends to finite piecewise smooth chains of zero boundary and homology by resolving into loops, approximation within separated neighborhoods and linearity (or smoothing the two dual currents). In particular
$$
  \iint L(X(x),X(y))\,d\mu(x)d\mu(y)=\int\alpha\wedge d\alpha . \tag{3}
$$
Indeed integration against $d\alpha$ in the second variable gives $\alpha$ modulo a closed form. Pair again with $d\alpha$. Only Proposition 1 is used, with no vanishing Betti number assumption.

Fix a finite family. Let $S$ be the disjoint union of its cuts, $\sigma$ their area measure, $T$ first return and $B$ their flow saturation. On conull sets $T$ is invertible and preserves $\sigma$. Rim orbits are null by countable bounded flow sweeps. Boxes give a positive minimum separation of hits. Recurrence in the short slabs gives both returns almost everywhere. The intervals between hits tile $B$ up to null sets with measure $dt\,d\sigma$ by invariance of volume in flow coordinates. In particular the return time is integrable. One may move all cuts a common sufficiently small time forward or backward with the same coding. The target has the same assertions, using $k(S)$, its transported measure, and its own roof times. The possibly irregular boundary of $k(D)$ has area zero. The return order is the same by $g$.

Use a real bounded invariant weight $w$ on $B$ such that $wX1_B$ has zero periods against every smooth closed one-form, integrated with $\mu$. Use $w'=w\circ h^{-1}$ on the target saturation. Restrict weights to sections by their invariant versions, or equivalently use their almost everywhere constant values along the roof fibers. Put $dm=w\,d\sigma$ on $S$.

For $x\in S$ write $i=i(x)$ for its disk, $j=i(Tx)$. Take two colors with times $-\epsilon$ (red) and $+\epsilon$ (blue), chosen inside all the flattened slabs with $2\epsilon$ below both hit separations. For each color form the edge $C_x$ going from center $p_i$ to $x$ by the straight segment on the colored level, along the oriented orbit to $Tx$ on that color's level, and by the reverse radial segment to $p_j$. Target edges $C'_x$ use target straight segments and the same labels. Write $C_x^r,C_y^b$ for the two colors.

For each color the mean signed cap current is zero by $T$-invariance. The mean of the orbit pieces is integration against $wX1_B$, or $w'Y1_{hB}$ on the target. The total variation of the mean of the unsigned lengths is dominated by a constant times volume for the orbit pieces, and has finite mass on the colored levels for the caps. Thus both kernels of edge integrals, such as
$$
                I(x,y)=\int_{C_x^r}\int_{C_y^b}L ,
$$
are absolutely integrable for $\sigma^2$. For cap against orbit integrate the inverse-square bound in the volume variable, and the two colors' cap sets have positive separation. The kernel means against $m^2$ are precisely the two weighted volume pairings in (3). This argument does not integrate along wild images of caps.

Record in $u(x)$ the end-minus-start vector of centers and the homology coordinates of the edge completed by chosen paths from a common base to the start and back from the end. Use a base per manifold component and identify the two colored center systems along the flow. Sweeping the edge through the time shift identifies the completed classes, using the corresponding shifted base paths. Use the $g$-images of base paths on the target. Changing a cap inside a chart does not alter this record. Thus a finite combination with $\sum c_x u(x)=0$ is a null-homologous cycle on both sides. Moreover $u\in L^1(\sigma)$ by testing against a finite basis of smooth closed forms and the length bounds, and
$$
                           \int u\,dm=0. \tag{4}
$$
Indeed the center coefficients cancel and the period assertion follows from the mean currents, with base paths canceling by stationarity.

## 4. The cap correction

Extend $b$ on cut pairs by zero for different cuts, writing $b_S$. For an endpoint $u\in D$ and a distinct point $z\in W$ off both radial paths, let $q(u,z)$ be the winding in target coordinates about $k(z)$ of the image under $k$ of the outward source radius followed by the reverse target radius. Thus
$$
 q(u,z)=b(u,z)-b(p,z)+d(u,z), \qquad |d|\le 1. \tag{5}
$$
Here $d$ is the angle change along the straight source radius about $z$ minus that along the straight target radius about $k(z)$, in turns. This follows by lifting the ratio along the source segment. With the opposite sign for the reversed cap the terms at $p$ cancel in any balanced combination. We hence use $\tilde q=b+d$ at each endpoint, extended by zero outside its chart.

For red caps on cut $i$, the blue orbit piece crosses the red level inside $D_i$ exactly at $Ty$ if $i(Ty)=i$, and has further hits in $W_i\setminus D_i$. For blue caps, the red piece crosses the blue level inside $D_i$ exactly at $x$ if $i(x)=i$, with possible further exterior hits. This ordering uses the red-before-blue convention. The expected counting measure of all hits on either such level under unweighted section measure is bounded by planar area. Indeed thicken the level by a sufficiently short time interval disjoint from the other color's endpoints, use the tiling by that color's roof intervals, and divide by the thickness. Thus path coincidences and all exceptional point-on-cap events have product measure zero, also for images of straight radii since $k$ preserves area. The two colored cap levels never meet. Separate finite arcs of the same orbit may be excluded since an orbit meets a section at countably many points.

Let $D_0(x,y)$ denote the sum of the following corrections. Against every blue orbit hit $z$ on a red level take the starting red term $\tilde q(x,z)$ minus the ending red term $\tilde q(Tx,z)$, with each term counted only on its own cut's level. Do the same with blue starting and ending terms against the red hits. For any admissible finite red and blue null combinations of edges, the double sum of
$$
                         K=I-I'-D_0
$$
with their coefficients is zero. To verify this, apply the oriented homeomorphism $g$ to both cycles, preserving topological linking. Replace image caps by the straight target ones. The change from image to straight, measured as old linking minus new linking, is the planar winding of the cap difference about each positively crossing opposite strand. This is the intersection formula for a planar closed chain filled in that level. It also holds for continuous cap paths by approximation avoiding the finitely many hits. With volume $dt\,du_1\,du_2$ the same sign applies to both colors by symmetry of linking. No smoothness of $g$ is used here. The center terms from (5) vanish by the boundary equations.

The exterior-hit terms are integrable by (2) and the counting bound. Their means against $m^2$ vanish by invariance of each endpoint distribution with the opposite edge fixed. The same holds for the bounded $d$ terms. The interior $b$ terms telescope pointwise, since red contributes $b_S(x,Ty)-b_S(Tx,Ty)$ and blue contributes $b_S(x,y)-b_S(x,Ty)$. Consequently
$$
 D_0=b_S(x,y)-b_S(Tx,Ty)+E,\quad
 E\in L^1(\sigma^2),\quad\int E\,dm^2=0. \tag{6}
$$
We have not integrated the two lifts.

## 5. Why the residual is integrable

Use coordinates on the essential linear span of $u$, of dimension $l$. Choose basis lists $P=(p_a)$ and $Q=(q_b)$ of generic red and blue **edge labels** (unrelated to the disk centers), with columns $u(p_a),u(q_b)$ invertible in these coordinates. These can be chosen from positive-product-measure sets by the definition of essential span. Write $v_P(x),v_Q(y)$ for the coordinate columns of $u(x),u(y)$ in these bases. Applying the null-combination identity to each edge minus its basis expansion gives almost everywhere
$$
 K(x,y)=K(x,Q)v_Q(y)+v_P(x)^tK(P,y)-v_P(x)^tK(P,Q)v_Q(y). \tag{7}
$$
All identities here hold on generic finite lists by avoiding a finite union of pairwise null sets and using Fubini. If $l=0$, $K=0$ almost everywhere.

Choose three independent eligible lists for each color so that all starting labels across the three lists are distinct and so are all return labels, and all slices of $I-I'-E$ against their elements are integrable. This is possible by nonatomicity and invertibility. In the finite disjoint union of closed disks, choose a fixed small separation so that a point is close to at most one list of starts and its return to at most one list of returns. Thus for every generic $x$ there is a blue list $Q$ separated at both ends. For this list $K(x,Q)$ is bounded in norm by a constant plus the sum of the absolute integrable slices of $I-I'-E$ over the three lists, by (6) and compactness off the diagonal. Denote that integrable majorant by $F(x)$. Likewise choose $P$ for $y$ with majorant $G(y)$. All nine matrices in (7) are fixed finite matrices. Hence
$$
 |K(x,y)|\le C\big(F(x)|u(y)|+|u(x)|G(y)+|u(x)||u(y)|\big).
$$
Now $K\in L^1$. Choose fresh generic **fixed** lists with integrable slices of $K$ and integrate (7). Equation (4) gives zero. It follows that the difference of lifts in (6) is integrable. Clip the single lift to $[-N,N]$ and take its difference under $T\times T$. These differences have zero signed mean and are dominated by the absolute value of the original difference since clipping is 1-Lipschitz. Dominated convergence proves $\int (I-I')\,dm^2=0$.

## 6. Removing the finite family

For bounded invariant functions $f$ supported on $R$, let $P(f)$ be the finite vector of integrals of $f\lambda(X)$ against volume for a basis of closed one-forms in cohomology. Choose finitely many bounded invariant functions $f_j$ whose images form a basis of this range. The images of $1_{B_n} f_j$ converge to that same basis and lie in the range. Since $P(1_R)=0$ by exactness, solve
$$
   P(1_{B_n})=\sum_j e_{nj}P(1_{B_n} f_j),\qquad e_{nj}\longrightarrow0
$$
for large $n$, with the empty sum permitted. Apply §5 with $w_n=1_{B_n}(1-\sum e_{nj} f_j)$. These weights are uniformly bounded and tend to $1_R$ in measure. Their transports by $h$ do likewise for $Y$. Pass to the limit in both weighted volume pairings by the integrable bound in (3), e.g. on a common almost everywhere convergent subsequence. The rest sets contribute zero. This proves the rim criterion, including the trivial case of no moving volume.

## 7. Verifying the rim criterion

Only a fixed narrow collar of the circle matters. For $z$ outside $D$ at small positive distance from the circle move $z$ radially outward to fixed collar distance inside $W$, keeping $u\in D$ fixed. At the far end $b$ is bounded uniformly. The straight source motion turns through at most half a turn. We estimate the lifted angle of the image motion about $k(u)$, integrated in $u,z$.

Split the motion into dyadic distance bands $[R,2R]$ from the rim, possibly with a partial initial band. The starting points $z$ whose paths use a given band have total area $O(R)$. On that piece join the image endpoints by a chord and refine dyadically. The chord costs at most half a turn. At mesh parameter $\rho=R2^{-j}$ at most $O(R/\rho)$ triangles are inserted. A change in lifted angle is a triangle winding, bounded by one and zero outside the triangle. The triangle area is $O(\rho^{2a})$, so this also bounds the integral of its absolute contribution in $u$ by area preservation. Exceptional polygon edges cost zero by the same argument. The polygons give the actual lifted change eventually for each fixed pair, by uniform approximation avoiding $k(u)$.

If the inverse exponent is available then the image path stays at least $C R^{1/c}$ from $k(u)$, since the entire source path in this band is at least $R$ from $D$. All sufficiently fine refinements with $\rho^a$ smaller than a fixed constant times $R^{1/c}$ contribute zero. Thus the integrated cost per band is at most
$$
 C R+C R^2\sum_{\rho=R2^{-j},\ \rho\gtrsim R^{1/(ac)}}\rho^{2a-1}.
$$
For $a>1/2$ even the infinite sum gives a summable bound in dyadic $R$. For $a=1/2$ with an inverse exponent the second term is $O(R^2(1+|\log R|))$. For $a<1/2$ it is $O(R^{2+(2a-1)/(ac)})$, summable by (1). This proves (2) and finishes the theorem.

## 8. Stress test of the hypothesis

Area preservation and continuity alone do not imply (2) on a prescribed cut. Place disjoint tiny round disks with centers on its rim, accumulating at one rim point with radii $r_j\to0$ geometrically, all inside $W$. For instance take centers at angular distances $2^{-j}$ from the limit and radii a sufficiently small constant times $2^{-j}$. In polar coordinates around each center rotate by $N_j$ turns on its inner half, decreasing smoothly to zero near the disk boundary. Use integers $N_j\ge r_j^{-4}$. This is an area-preserving homeomorphism, with the isotopy obtained by scaling all the angles continuous also at the limit point by the diameter bound. Lift the pair angle along that isotopy starting at zero. On pairs in the same inner half the lift at time one equals $N_j$, although the endpoint map there is the identity. Each side of the rim occupies area at least a constant times $r_j^2$ in that half for large $j$. Thus (2) diverges, for any lift. This does not exclude other cuts or show a change of helicity.

## Sources

1. O. Edtmair and S. Seyfaddini, [A universal extension of helicity to topological flows](https://arxiv.org/abs/2508.10609), Theorem 1.3 and Remark 1.7. See also [Symplectic Weyl Laws](https://arxiv.org/abs/2512.05454), §4.4.
2. D. Kotschick and T. Vogel, [Linking numbers of measured foliations](https://arxiv.org/abs/math/0111209), §2, Proposition 1, in particular the kernel identity (4). We use the linking form itself, without invoking a global theorem for manifolds of first Betti number zero.
