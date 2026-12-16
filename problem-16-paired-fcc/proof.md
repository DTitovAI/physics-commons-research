# Three stacks of reinforcing layers for the pyrochlore net

**Claim.** For every integer $m\ge3$ there is an equal-sphere packing strictly jammed with respect to every finite-index sublattice of its given periods. Its density is
$$
\phi_m=\frac{\pi}{3\sqrt2}\left(1-\frac{(m-2)^2(4m-5)}{8m^3}\right)
\longrightarrow\frac{\pi}{6\sqrt2}.
$$
These are finite periodic packings, not a jamming claim about the limiting unreinforced net. The matching lower bound in [bound.md](bound.md) concerns the specified paired-contact class.

## Coordinates

Use primitive integer coordinates with $e_0=0$ and $e_1,e_2,e_3$ the coordinate vectors. The physical map $T x=(\sum x_j){\bf 1}-x$ takes the lattice onto the even-sum cubic lattice. Its determinant is 2 and its shortest differences are precisely the twelve $T(e_a-e_b)$ for distinct $a,b\in\{0,1,2,3\}$, of squared length 2. Use spheres of radius $1/\sqrt2$. Keep the base sites of parity $e_0,e_1,e_2,e_3$, and also all sites satisfying at least one of
$$x_i=-1,0,1\pmod{2m},\qquad i=1,2,3.$$
A period lattice is $2mT\mathbb Z^3$. Among the four nonbase parities three have two odd coordinates, one has three. An odd coordinate can avoid a stack in $m-2$ ways, an even one in $m-1$ ways. Thus $8m^3-(m-2)^2(4m-5)$ spheres lie in a period of volume $16m^3$. For example $m=1024$ gives $0.37213528$ rounded up. The cell is very large. This is an analytical construction.

## A compressed equilibrium on one stack

First keep just the base and one family of slabs perpendicular to the coordinate $i$. In the lateral coordinates write $t_0,t_1,t_2$ for zero and the two lateral primitive vectors, and $c=t_1+t_2$. Below, labels of sites are taken modulo 2, directions are actual vectors, and $q_a=e_i-t_a$. At even height the three base labels are $t_a$. At odd height just the label 0 is in the base. Work around each slab with signed height $h\in[-2,2]$ relative to its center. All other base contacts retain weight 1.

* Inclined bonds between two full layers have weight $1/4$. On the outer cuts from $|h|=1$ to $|h|=2$, use $1/4$ on base-base bonds and $3/8$ on the others.
* In the plane $h=0$ use $1/6$. For $h=\pm2$, let $r=\operatorname{sign}(h)$. From $t_a$ to $t_b$ give the edge with displacement $\epsilon(t_b-t_a)$ weight $1-r\epsilon\,3/16$, for $\epsilon=\pm1$.
* For $h=\pm1$ give edges incident on a lateral zero label weight $1/6$. From $c+t_a$ to $c+t_b$ with displacement $\epsilon(t_b-t_a)$ use $1/6+r\epsilon/16$.

This is orientation independent. All the weights are positive. To check balance use the primitive vectors before applying $T$. The base with unit weights balances by opposite pairs. At $h=2$ the change from the original downward bond $-q_a$ to three downward bonds is
$$\frac38(t_b+t_d-2t_a),\qquad \{a,b,d\}=\{0,1,2\}.$$
The in-plane bias supplies precisely the opposite. At $h=1$ the site with label $c+t_a$ lacks the outward bond $q_a$, so the inclined bonds sum to
$$\frac38(q_b+q_d)-\frac14(q_a+q_b+q_d)=-\frac18(t_b+t_d-2t_a).$$
The in-plane bias again cancels this. Label zero and height zero balance directly. The negative face follows by inversion.

Per $2\times2$ lateral repeat the total weight in each inclined direction on each modified cut is still 1, from $4/4$ or $1/4+2(3/8)$. For each tangential direction the three full layers carry $12/6=2$ in place of the original 2. Biases cancel in opposite pairs, including on the two exterior planes. Thus every one of the six unoriented directions has the original weight sum $2m^3$ per period.

Average the three single-stack stresses by extending each by zero outside its own edges. The support covers all the base edges and all the edges internal to every slab. A contact between extra sites from different stacks may be unused. Omitting such unilateral constraints suffices for rigidity. The six physical direction dyadics sum to $4I$, so the macroscopic stress is isotropic and strictly compressive.

## All period enlargements

Treat the positive edges first as bars. Every slab contains a face-connected assembly of rigid regular tetrahedra and octahedra. For clarity, in physical space the four even-sum corners of each unit cube form a tetrahedron. Around each odd-sum lattice point the six nearest even-sum points form an octahedron. These fill space face to face, as seen by cutting off the four odd corners of each cube. Both cells have primitive $i$-height range exactly one with integral endpoints, since the coordinate is a signed half-sum of the physical coordinates. Hence between adjacent full layers these cells tile the whole strip. Interior points of any two cells can be joined inside the strip by a polygonal path avoiding the edges and crossing faces transversely. The two strips of a slab share a full plane of sites. Each strip has all its cell edges in the positive support. A tetrahedron is infinitesimally rigid. For an octahedron with vertices $\pm e_j$ in Cartesian axes, write their velocities as $a_j\pm b_j$. Equating the four coefficients in the two signs on all edges between axes $j,k$ gives
$$
 (a_j-a_k)_j=(a_j-a_k)_k=0,\quad (b_j)_j+(b_k)_k=0,\quad (b_j)_k+(b_k)_j=0.
$$
Thus all $a_j$ coincide and the $b_j$ are columns of a skew matrix. Rigid motions matching on three noncollinear points coincide. Intersecting slabs in different families have such points in common, giving one rigid motion on their entire union.

Subtract this motion. Through every base vertex of label $e_a$ run three doubly infinite base chains in independent directions $e_b-e_a$, $b\ne a$. Along each the longitudinal velocity is constant. Each chain meets a slab since some coordinate advances by one in absolute value. Thus every base velocity vanishes. This bar argument did not require periodic velocities.

For a finite period enlargement write a velocity as $v(p)=Hp+u(p)$ with $u$ periodic on that enlargement. Every allowed contact derivative $d\cdot(v(p+d)-v(p))$ is nonnegative. Its weighted sum over one enlarged cell is a strictly positive multiple of $\operatorname{tr}H$, as the $u$ terms cancel by equilibrium and the dyadic sum is isotropic. Nonincreasing volume requires $\operatorname{tr}H\le0$. Hence every derivative on the support vanishes, reducing to the bar case.

This also excludes continuous escapes with zero initial derivative. In a fixed finite enlargement remove translations and use polar decomposition to remove cell rotations. Any noncongruent admissible configurations tending to this one would yield, by normalizing the finite displacement and cell increment vector and passing to a subsequence, a nonzero feasible infinitesimal motion in that gauge. This contradicts the preceding result. The proof applies to every finite enlargement separately.
