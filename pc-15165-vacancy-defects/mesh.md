# Six boundary forces and two sufficient rigidity tests

All distances are in units of one lattice spacing. Write $A_0=\sqrt3/4$. We prove part 3 of [the theorem](proof.md) and the boundary estimate needed in [the intrinsic test](insertion.md). We build on the six-site area identity and the outward rays in [Goel, Section 7](https://doi.org/10.5281/zenodo.24569390).

## 1. The boundary quadratic

Identify the plane with $\mathbb C$, let $\omega=e^{i\pi/3}$, $w_j=\omega^j$ and use cyclic indices modulo six. Let $x_j=w_j+u_j$ be the vertices of an oriented boundary hexagon, $b_j=x_{j+1}-x_j$, $D=\sum|u_{j+1}-u_j|^2$, $S=\sum w_j\cdot u_j$, $Q=\frac12\sum\det(u_j,u_{j+1})$ and $\Lambda_b=\sum(|b_j|^2-1)$. The signed area deficit $d=6A_0-\frac12\sum\det(x_j,x_{j+1})$ satisfies
$$
 \Lambda_b=D+2S,\qquad d=-2A_0 S-Q,\qquad
 B:=d+A_0\Lambda_b=A_0D-Q.
$$
These follow by expanding and using $w_{j-1}+w_{j+1}=w_j$. In the orthonormal complex Fourier basis $\omega^{kj}/\sqrt6$, the eigenvalues of $B$ are
$$
 \lambda_k=2A_0(1-\cos(k\pi/3))-\tfrac12\sin(k\pi/3)
  =(0,0,\sqrt3/2,\sqrt3,\sqrt3,\sqrt3/2)_k .
$$
For the real gradient, expressed as six complex numbers,
$$
 h_j=\nabla_{u_j}B=e^{i\pi/6}b_{j-1}-e^{-i\pi/6}b_j,
 \qquad B=\sum_{k=2}^5 \frac{|\widehat h_k|^2}{4\lambda_k}
 \le\frac1{2\sqrt3}\sum_j |h_j|^2. \tag{1}
$$
In particular no absolute displacement enters (1).

Suppose each vertex sees a fan of four consecutive positively oriented triangular faces on the exterior, starting on the ray to the preceding vertex and ending on the ray to the next. The face discrepancy is
$$
 J(T)=|v'-\omega v|,\qquad
 J(T)^2=\tfrac12\sum_{\text{sides}}\ell^2-2\sqrt3 A_T,
$$
where $v,v'$ are the successive edge vectors from one corner in positive order. The second formula follows by expanding, so the chosen corner is immaterial. For fan vectors $v_0=-b_{j-1},\ldots,v_4=b_j$,
$$
 h_j=-e^{-i\pi/6}\sum_{l=0}^3\omega^{3-l}(v_{l+1}-\omega v_l).
$$
A face meeting at most two boundary vertices contributes a vector of norm at most $\sqrt2 J(T)$ to $h$. If all the incident exterior faces have this property, (1) yields
$$
 d\le B\le\frac1{\sqrt3}\left(\sum_{T\text{ in fans}} J(T)\right)^2 \tag{2}
$$
for boundary sides at least one. Each distinct face occurs only once in the sum.

In a lattice mesh minus the vacancy star, the first and last faces in each fan are shared and the two middle ones are not. In this case
$$
 B\le\sqrt3\sum_{T\text{ in fans}}J(T)^2. \tag{3}
$$
Indeed write the last contribution at $j$ as $a_j$, and the two middle ones as $s_j,t_j$. The same face as $a_j$ contributes $\bar\omega a_j$ at $j+1$. To check this cancel the common factor $-e^{-i\pi/6}$ and put $v$ equal to the vector from $x_j$ to the third vertex. The two expressions are $b_j-\omega v$ and $-(v-b_j+\omega b_j)$. Thus $h_j=s_j+t_j+a_j+\bar\omega a_{j-1}$. At frequency $k$ the squared row norm is $2+|1+\omega^{-k-1}|^2$, which is $2,3,5,6$ for $k=2,3,4,5$. Divide by $4\lambda_k$ in (1) and use Parseval. The largest quotient is $\sqrt3$.

## 2. Mesh with no absolute displacement bound

Choose a vacancy, translated to the origin, and a labeling $\psi$ of a packing by the remaining lattice sites which agrees with the identity except on a finite set. Keep the old elementary triangles not incident to the vacancy. The boundary is $x_j=\psi(w_j)$. Whenever all these intact triangles retain positive orientation,
$$
 d=\sum_{T\ \mathrm{intact}}(A_T-A_0). \tag{4}
$$
Indeed in a large unchanged hexagon the signed face areas cancel along all internal sides and leave the outer area minus the signed area of the inner hexagon. No embedding assumption beyond the signs is needed for (4).

Assume all images of old neighbor bonds have lengths in $[1,11/10]$. Each intact face stays nondegenerate. Two neighboring faces must have their opposite points on opposite sides of the common edge. In fact put a common edge of length $l$ horizontally from 0 to $l$. Either opposite point has first coordinate within $0.105/l$ of the midpoint by subtracting squared distances. Its absolute height is between $\sqrt{1-0.655^2}$ and $1.1$. Two on the same side would have distance less than one. Propagation from infinity therefore gives all positive signs, since the intact mesh is edge-connected.

On the box of squared sides $[1,1.21]^3$,
$$
 A_T-A_0\ge\sqrt3\,J(T)^2
$$
strictly except at the unit equilateral triangle. Equivalently $7A_T\ge A_0+(\sqrt3/2)\sum\ell^2$. By area concavity in squared sides, established in [Section 3](proof.md), check the four sorted corners. With $q_i=\ell_i^2$, the test after squaring is $49[(\sum q_i)^2-2\sum q_i^2]\ge3(1+2\sum q_i)^2$. The [rational check](check.py) gives strictness at all but the unit corner, hence throughout the box except there. Equations (3) and (4) force every intact triangle to be unit equilateral. Its orientation and a fixed outer edge propagate all positions. This proves the bond test.

## 3. A clipped ray estimate

Now assume that every point lies within $R=7/25$ of a lattice site. The nearest sites are unique and distinct because $2R<1$. Outside a compact set they are occupied in place. Inside, counting the finite difference leaves exactly one omitted site. Translate it to zero. The resulting labeling has $|u|\le R$ at every site. Each intact face retains positive orientation, since under linear interpolation the original minimum width $\sqrt3/2$ can drop by at most $2R$, ruling out a collinear image at every intermediate time. Bond lengths in the final configuration are in $[1,1+2R]$.

For any triangle with sides in that range use
$$
 A_T-A_0\ge a\sum_{\text{sides}}\min(\ell-1,R),\qquad a=19/100. \tag{5}
$$
Here area is separately concave in the **lengths**. For a variable side $x$ and fixed other sides $y,z$, write $F=16A^2=((y+z)^2-x^2)(x^2-(y-z)^2)$. The derivative of $2FF''-(F')^2$ is $-48xF$, so this expression is nonpositive from the lower triangle endpoint onward. This proves the stated concavity. Split each interval at $1+R$. It suffices to check the ten sorted triples from $1,1+R,1+2R$. The check uses Heron's squared formula and $\sqrt3<1.733$ for positive charges. There is strict slack except at the all-unit corner. Separate concavity gives strictness off that corner.

From each $w_j$ follow the three outward rays of old unit steps $e\in\{w_{j-1},w_j,w_{j+1}\}$. These eighteen rays are edge-disjoint and contain no boundary edge. For a fixed direction, parallel lines through ring vertices either cross the vacancy or contain a boundary edge, with the two rays in each line pointing away from the gap. Every ray edge occurs in two intact faces. On each ray the sum of $\ell-1$ dominates $-e\cdot u_j$ by projecting on the old direction and telescoping to the fixed exterior. **Clipping each summand at $R$ preserves the bound** $(-e\cdot u_j)_+$, since the target itself is at most $R$. Consequently
$$
 d\ge 2aL,\qquad L=\sum_{j,e}(-e\cdot u_j)_+ .
$$
Since the three directions sum to $2w_j$, we have $S+L=\frac12\sum_{j,e}|e\cdot u_j|\ge(\sqrt3/2)\sum_j|u_j|$. The last inequality follows by reducing a unit vector to within $30^\circ$ of the nearest unoriented axis and summing the absolute projections.

Put $z=A_0-a>0$. The same Fourier modes as in Section 1 give $\max_k[2z(1-\cos(k\pi/3))-\sin(k\pi/3)/2]=\sqrt3-3a$ at $k=4$. Hence
$$
 0\le d-2aL=-2a(S+L)+zD-Q-z\Lambda_b
 \le \left[(\sqrt3-3a)R-\sqrt3 a\right]\sum_j|u_j|.
$$
The coefficient is negative since $1.733(R-a)<3aR$. Thus the boundary is fixed. Equations (4) and (5) then force every intact triangle to be unit equilateral, so the exterior propagates as before. This proves the displacement test.
