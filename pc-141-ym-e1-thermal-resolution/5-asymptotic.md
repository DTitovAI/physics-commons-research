# 5. Leading coefficient at fixed size

This is an independent check of the coupling dependence in [section 2](2-trace.md), and a limit on how short the periods in [section 4](4-block.md) can be. **Every length in this section is fixed as $b\to\infty$.**

For a periodic four-rectangle $\mathcal R$ of sides $L_i\ge1$ let $v=\prod_i L_i$, $l=3(v-1)$ and let $\tau$ be its number of spanning trees, using one unoriented edge for each positive link. Thus parallel links count separately. Loops do not belong to a tree. Set $\tau=1$ at one vertex. With the shifted action and probability Haar measure of section 2,
$$
 Z_b(\mathcal R)\ \sim\
 \frac{(2/\pi)^{l/2}}{8\pi^2\,v^{3/2}\tau^3}
       b^{-(9v-3)/2}\log b . \tag{11}
$$
The subscript refers to the coupling, not a time length. The estimate includes a side of length one and periods of length two. No continuum or thermodynamic limit is taken.

## 5.1. Gauge coordinates and domination

Keep the four based holonomies $H_i$ and the tree in section 2. For the $l$ free links apart from those four, use coordinates $U_e=U_e^\circ(H)\exp y_e$ where the reference links are constant on each closing seam and trivial elsewhere. Use the imaginary quaternions for the logarithms with $|y_e|\le\pi$. Boundaries of these charts have measure zero. The action without the factor $b$ is $\mathcal S=\sum A_p$.

There is a number $c_{\mathcal R}>0$ such that
$$
 \mathcal S\ \ge\
 c_{\mathcal R}\bigg(\sum_e|y_e|^2+\sum_{i<j}|X_i\times X_j|^2\bigg),\qquad
 X_i=\operatorname{Im}H_i .
$$
Indeed the coordinate sheets already bound the second term. Every retained triangular plaquette in section 2 equals one at the reference links for arbitrary $H$. Inverting that triangular construction writes each free link as a fixed word in the holonomies and the retained plaquettes. Replacing the latter by identities gives its reference link. The chord distance is bounded by summing the changes for the finitely many factors in the word, including repetitions. Geodesic distance is at most $\pi/2$ times chord distance. Squaring and summing proves the assertion. No volume-uniform inverse estimate is used here.

Contributions where any $H_i$ stays outside fixed small neighborhoods of the two centers are $O_{\mathcal R}(b^{-3l/2-3})$. Indeed the $y$ integrals are Gaussian bounded and the largest-radius integral in (7), restricted away from zero, costs $O(b^{-3})$. Flip the sign of all links closing a given direction if necessary. Each plaquette has an even number of such signs and these operations preserve measure. Near the centers it therefore suffices to take the positive scalar branch of every $H_i$ with combined density
$\prod_i \pi^{-2}(1-|X_i|^2)^{-1/2}\,d^3 X_i$.
This already sums the sixteen sectors. The other link densities in geodesic coordinates are $(2\pi^2)^{-1}(\sin|y_e|/|y_e|)^2$.

## 5.2. The small-field quadratic integration

Let $D$ be the oriented ordinary real plaquette coboundary restricted to the $l$ free link columns. It acts separately on each of three colors. Write $h_i(x_i)=\mathbf1_{x_i=L_i-1}$. For small $X,y$ the plaquette logarithms are, up to a consistent orientation,
$$
 Dy+F(X)+O_{\mathcal R}\big((|X|+|y|)(|y|+|\wedge^2 X|)\big),\quad
 F_{ij}(x)=2h_i(x_i)h_j(x_j)(X_i\times X_j).
$$
Here $X$ is the matrix with four vector columns and $|\wedge^2 X|^2$ is the sum of squared cross products. At $y=0$ only double wraps contribute. The identity $[H_i,H_j]-1=(H_iH_j-H_jH_i)H_i^{-1}H_j^{-1}$ gives the stated remainder even when the vectors are nearly parallel. The derivative in $y$ at zero fields is $D$, and smoothness on the fixed finite rectangle controls its change. The cost of a small logarithm $q$ is $|q|^2/2+O(|q|^4)$.

The image of $D$ is the full space of exact two-cochains. To set the omitted link coordinates to zero one may subtract a gradient to kill the tree and then subtract linear combinations of the flat seam cochains $h_i$ to kill the four origin closing links. The remaining columns are independent, for example by triangular inversion. The orthogonal projection of $F$ off this image is its constant part, with $ij$ component $2(X_i\times X_j)/(L_i L_j)$. To check this, write $h_i=1/L_i+\partial_i u_i$ with $u_i$ periodic, and likewise for $h_j$. The difference $h_i h_j-1/(L_i L_j)$ is a curl, by taking the difference of $u_i h_j$ in direction $i$ and adding the difference of $u_j/L_i$ in direction $j$. These two link components create no other curls. Constant two-cochains are perpendicular to every periodic curl.

After $\sqrt b\, y=Y$, the quadratic integral over $Y$ therefore contributes
$$
 \frac{(2\pi)^{3l/2}}{\det(D^*D)^{3/2}}\,
 \exp\left(-2b v\sum_{i<j}\frac{|X_i\times X_j|^2}{L_i^2 L_j^2}\right). \tag{12}
$$
The following limit argument justifies this Gaussian calculation only in the region giving the logarithmic coefficient. It avoids extending a formal Taylor series across flat directions.

## 5.3. Integration around the rank-one directions

Set $W_i=v^{1/4}X_i/L_i$. The twelve-dimensional Jacobian is one. The exponential in (12) becomes $\exp(-2b|\wedge^2 W|^2)$. Put $W=r\omega$ on the unit sphere $S^{11}$ of real $3$-by-$4$ matrices. We may restrict to $r\le r_0<1$ so small that the positive-branch densities are bounded, by the preceding exterior estimate. The part $r\le b^{-1/4}$ is $O_{\mathcal R}(b^{-3l/2-3})$ by volume.

On the sphere the zero set is the smooth compact rank-one manifold
$\mathcal M=(S^2\times S^3)/\{\pm1\}$, with simultaneous signs, parametrized by $u w^t$. The induced metric is the product metric locally, hence its volume is $4\pi^3$. At the coordinate matrix with only the $(1,1)$ entry nonzero the normal space in the sphere is the opposite $2$-by-$3$ block. The derivative of the minors there is isometric on this block. Orthogonal changes of rows and columns give the same result everywhere. In a fixed small tubular neighborhood with normal coordinate $\xi$, one has $|\wedge^2\omega|^2=|\xi|^2+O(|\xi|^3)$ uniformly, and the volume density at $\xi=0$ is one. Outside the tube the minors are bounded away from zero, giving $O_{\mathcal R}(b^{-3l/2-3})$ by integrating $r^{11}\exp(-c b r^4)$.

Inside the tube with $b^{-1/4}<r<r_0$, put
$$
 r=b^{-s},\qquad \xi=\frac{z}{\sqrt b\,r^2}.
$$
The volume factor $r^{11}|dr|\,d^6\xi$ becomes $b^{-3}\log b\,ds\,d^6z$. For each $0<s<1/4$ and fixed $Y,z$, both $r$ and $|\xi|$ tend to zero. The scaled cross products have finite limits, given by the linearized minors. Thus the remainder in the logarithms times $\sqrt b$ tends to zero. The integrand after removing the displayed scale and $b^{-3l/2}$ is bounded by a constant times $\exp[-c_{\mathcal R}'(|Y|^2+|z|^2)]$ from section 5.1 and the tubular estimate. This remains true with the domain indicators, extended by zero. Apply dominated convergence on the normal bundle using finitely many local frames. Integration in $Y$ of the limiting quadratic form now gives the determinant in (12) and the remaining Gaussian $\exp(-2|z|^2)$. The contribution of the holonomies including their Haar factors is
$$
 \pi^{-8}\cdot\tfrac14\cdot 4\pi^3\cdot(\pi/2)^3=\frac1{8\pi^2}.
$$

As a check, choose instead the column of $W$ of largest norm $\rho$ as pivot, and write it as $\rho u$. The other three columns have parallel components $\rho t_i$, $|t_i|\le1$, and perpendicular components $z_i/(\sqrt b\,\rho)$. The measure before the Haar constant is $b^{-3}|d\rho|/\rho$ times angular, $t$ and $z$ measure. The limiting transverse integral is $\pi^3/[8(1+|t|^2)^2]$, by the determinant of $(1+|t|^2)I_3-tt^t$ in each of the two transverse directions. Summing the integrals of $(1+|t|^2)^{-2}$ over the four pivot charts gives half the area of $S^3$, namely $\pi^2$, by radial projection of the cube faces with the pivot positive. Together with the $S^2$ area and logarithmic interval of length $1/4$ this gives the same factor. Pivot ties have zero measure.

## 5.4. The finite determinant

On all link columns, the nonzero squared singular values of the curl are the nonzero scalar graph Laplacian eigenvalues, each repeated three times. This follows at each nonzero momentum from exterior multiplication by the forward-difference vector. The product is $(v\tau)^3$ by the matrix-tree identity. A kernel basis $K$ consists of the $v-1$ rooted gradient columns and the four seam columns. Its minor on the omitted tree and origin closing links has determinant of absolute value one. Its Gram determinant is $\tau v^2$. The gradient block has determinant $\tau$, and after projecting out gradients the seam columns become constants of squared norms $v/L_i^2$ in distinct directions.

For clarity, complete an orthonormal basis of the row space of the full curl with the columns of $K(K^*K)^{-1/2}$. The complementary minors of this square orthogonal matrix agree in absolute value. Restricting the full curl to the retained columns therefore multiplies the product of nonzero squared singular values by $1/\det(K^*K)$. This yields
$$
                     \det(D^*D)=v\tau^2.
$$
The empty determinant is one. Multiplying (12) by the $l$ Haar densities at zero and the holonomy factor proves (11).

## 5.5. Consequence for short-period tests

Let $c_{\mathcal R}$ now denote the explicit coefficient in (11). For any fixed spatial rectangle and fixed period $n$ the purity satisfies
$$
 \frac{Z_b(2n)}{Z_b(n)^2}\sim
 \frac{c_{(2n,\mathbf L)}}{c_{(n,\mathbf L)}^2}
 \frac{b^{-3/2}}{\log b}.
$$
In particular a fixed finite list of fixed-site purity tests cannot keep a threshold above one half as $b$ tends to infinity. The formula alone gives no extrapolation when the number of sites grows. The explicit inequalities (4) and (6) remain valid in that regime.
