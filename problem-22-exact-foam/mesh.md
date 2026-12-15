# A six-cell junction with an exactly optimized profile

Use a cube $[-R,R]^3$ at an octahedral junction. In the original cone each point belongs to the signed coordinate attaining $\max(|x|,|y|,|z|)$. Write $r=\max(|x|,|y|)$. Allow the upper and lower caps to approach one another. More precisely take $0<a<R$ and functions $g_+,g_-$ with values in $[0,R]$, both absolutely continuous, zero on $[0,a]$, positive on $(a,R]$, strictly below $R$ for $r<R$, and equal to $R$ at $R$. Use $z\ge g_+(r)$ for the top, $z\le-g_-(r)$ for the bottom, and partition the gap by the signed horizontal coordinate attaining $r$. The central square is a **single** interface. The unchanged cone is the case $a=0$, $g_\pm=r$. The boundary traces of the partitions agree up to lower-dimensional sets, with no additional area on cube faces.

**Theorem 2.** The unique least-area profile in this family, including $a=0$, is symmetric. Define
$$
 s=1/\sqrt2,\quad c=\sqrt3/2-s,\quad
 p(x)=s+c/x,\quad F(x)=p(x)/\sqrt{1-p(x)^2}.
$$
Take the unique $T>1$ solving
$$
 \int_1^T(F(x)-1)\,dx=1 .
$$
Then $a=R/T$ and $g_\pm(r)=a\int_1^{r/a} F(x)\,dx$ for $a\le r\le R$. The optimum interface area in the cube is
$$
 E_* = 8R^2\left(s+p(T)+\sqrt{1-p(T)^2}\right). \tag{2}
$$
This is also the infimum for continuous piecewise-linear profiles with rational knots and values for rational $R$. The strict curvature of the optimum on $(a,R)$ prevents attainment by any fixed finite broken line.

## Proof

The area of a square of radius $r$ is $4r^2$. Its radius function has unit gradient almost everywhere. The four diagonal rays in the horizontal section have length element $\sqrt2\,dr$ each. Consequently averaging $g_+$ and $g_-$ preserves the contribution of the vertical walls, and convexity of $\sqrt{1+w^2}$ reduces the cap area, strictly unless the two derivatives agree almost everywhere. With their common average $g$ the total is
$$
 E=4a^2+16\int_a^R r\sqrt{1+g'(r)^2}\,dr+8\sqrt2\int_a^R g(r)\,dr .
$$
For $p_a(r)=s+ca/r$ the tangent inequality $\sqrt{1+w^2}\ge p_a w+\sqrt{1-p_a^2}$ and $(rp_a)'=s$ give
$$
 E\ge L(a)=4a^2+16R^2p_a(R)+16\int_a^R r\sqrt{1-p_a^2}\,dr .
$$
Equality requires $g'=F(r/a)$. At $a=0$ take $p_0=s$ by continuity and obtain $12\sqrt2 R^2$. For $a>0$, using $\sqrt{1-(s+c)^2}=1/2$,
$$
 L'(a)=16c\left(R-a\int_1^{R/a} F(x)\,dx\right)
      =16ca\left(1-\int_1^{R/a}(F(x)-1)\,dx\right).
$$
The last integral, as a function of $R/a$, is strictly increasing from zero to infinity, since $F(x)-1$ is positive and asymptotic to $2\sqrt2 c/x$. Thus $L$ decreases then increases. Its minimum is attained with the stated boundary data, so this bound is sharp. Integrating the derivative of $r^2\sqrt{1-p_a(r)^2}$ gives (2). Piecewise-linear interpolation with rational data approximates the admissible increasing profile and its derivative in $L^1$, proving the infimum assertion.

## Exact numerical enclosures

For $d=\sqrt{3/2}-1$ put $U(x)=\sqrt{(x-d)^2-2d^2}$. Then
$$
 \int_1^t F(x)\,dx=U(t)-U(1)+2d\log\frac{t-d+U(t)}{1-d+U(1)} .
$$
The derivative is $(t+d)/U(t)$. [profile.py](profile.py) uses outward rational rounding and a positive series with a tail bound for the logarithm. The signs at two rational arguments certify
$$
 6.2324333093<T<6.2324333094,\qquad
 0.00763648<12\sqrt2-E_*/R^2<0.00763650 .
$$

## Periodic gluing and the finite example

Tile space by unit cubes centered at integer points. For centers of even coordinate sum give the entire cube to that center. In each remaining cube use the six-label rule above at $R=1/2$, with each label assigned to the adjacent even center in its signed coordinate direction. All cubes use the same vertical axis. Cell interiors join through the relative interiors of their shared square faces. The even lattice has covolume two and acts transitively on cells. Hence the volume is exactly two and there is one odd cube per primitive domain. The full area at unit volume is $2E/2^{2/3}$. For $a=0$ the cells are the rhombic dodecahedra of the face-centered cubic lattice. At the optimum the normalized area lies between $5.3429869654$ and $5.3429869656$.

[mesh.py](mesh.py) gives a rational profile with 20 intervals. Coordinates are integer multiples of $1/131072$. A cap band has four planar trapezoids on each side, and the diagonal side walls give four additional panels, with zero-width inner edges reduced to points. Each quadrilateral is triangulated once. The two translated copies of each oriented panel are assigned to the cell at zero with opposite orientations and the corresponding neighbor displacement. The exported period basis and neighbor displacements are in physical integer units. Only the triangle vertex arrays are in the scaled integer units. The following command prints the mathematical mesh in its own format.

~~~text
python3 mesh.py --faces
~~~

The routine with no argument checks all translated face partners, oriented edge pairs, single vertex links, Euler characteristic, determinant volume and the area using integer square roots and cube comparisons. The gluing description proves the partition property. The cell has 956 triangles and 480 vertices and satisfies
$$
 5.34299600 < A_{\rm full}/V^{2/3} < 5.34299602 .
$$
It is within $0.00000906$ of the profile optimum. This family cannot meet the benchmark record line $5.28833$. The computation illustrates the local operation, with no claim of an official checker run.
