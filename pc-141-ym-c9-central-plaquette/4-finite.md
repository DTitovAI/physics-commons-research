# 4. Explicit finite-volume enclosures and an obstruction to this test

The bounds here can be used without assigning numerical values to the constants in the asymptotic analysis. For $b\ge1$ put
$$
 L_b=\max(0,1-3/b),\quad
 A_b=1-\frac{16 L_b^2}{27b},\qquad
 B_b(u)=\max\left(L_b,1-\frac{4u}{3b}-\frac{320}{3b^2}\right).
$$
For either geometry the central mean satisfies
$$
                 B_b(1)\le\mu\le A_b.
$$
For the free cube replace 1 on the lower side by
$$
 u_b=\min\left(1,\frac{45}{61}+\frac{482}{915}\frac{10\sqrt{240}}{\sqrt b}\right).
$$
The constants are conservative. In particular the last improvement may be inactive.

To verify the bounds, put $D=|I-U|=|X-Y|$ in the selected crossing frame. Each one-dimensional projection of $X-Y$ along a unit vector has second moment at most $1/b$ by the exponential moment in [section 1](1-cuts.md). This gives $\mathbb E D^2\le18/b$. The same exponential moment gives two-sided tails bounded by $2e^{-bt^2/2}$ and fourth moments at most $16/b^2$. Average the projection direction over the 17-sphere. Its fourth power averages to $3D^4/(18\cdot20)$, by rotation symmetry and the identity for the square of the sum of the squared coordinates. Thus $\mathbb E D^4\le1920/b^2$.

For eigenangles $\alpha_j$, put $d_j=|1-e^{i\alpha_j}|$. Since their sum is zero modulo $2\pi$, the squared sum of the sines is $d_1^2d_2^2d_3^2/4$. Hence
$$
 0\le D^2-|J(U)|^2
 =\tfrac14\sum_j d_j^4+\tfrac1{12}d_1^2d_2^2d_3^2\le D^4/3.
$$
For the last step use $d_3^2\le4$ and $4d_1^2d_2^2\le D^4$. Consequently
$$
 \frac{4v}{3b}\le1-\mu\le\frac{4v}{3b}+\frac{320}{3b^2}.
$$
Use $0\le v\le\mu\le1$ and (4) to obtain the common enclosure.

For the refinement, use the notation of [section 2](2-center.md). The exact group identity for the six loops before taking fields is
$$
 U_{X'}=U_Z U_{Y'}^\dagger U_X U_{Z'}^\dagger U_Y.
$$
Indeed in the ordered tree the five remaining links from $2$ to $12$, $3$ to $13$, $3$ to $23$, $13$ to $123$, $23$ to $123$ are $A,B,C,D_0,E$ in shorthand for vertices. The loops $X,Y,Z$ have matrices $A^\dagger,C^\dagger,B$, respectively. The others are $BD_0 E^\dagger C^\dagger,D_0^\dagger,EA^\dagger$. For a product of unitary matrices the error after summing the linear defects is bounded in Frobenius norm by the sum over pairs of products of the defect norms, by telescoping. The real-linear map $J$ has norm at most one and kills identity. Therefore, with $\|F\|_{\rm av}=(F,F)^{1/2}$,
$$
 \|X+Y+Z-X'-Y'-Z'\|_{\rm av}
 \le \sqrt{b/8}\cdot10\sqrt{1920}/b .
$$
Let $r=v-2a-c-2t$, $s=w-2d-c-2t$. Each is bounded in absolute value by the right hand side, by (3) and Cauchy–Schwarz. The exact value of the nonnegative certificate is $675-915v+361r-121s$. This proves the stated refinement.

## Why these tests cannot give equality at fixed coupling

Even at the level of the leading constraints (4), (6), (7), (8) with unit mean on their right sides, take $a=d=c=t=1/10$, $v=w=1/2$. A second feasible point is $a=d=c=t=3/25$, $v=w=3/5$. Indeed for $x=a=d=c=t$ the relation is $v=w=5x$. The symmetric directions of the two pairs in (7) give entries $1-6x,0$ and the antisymmetric block is
$$
 \begin{pmatrix}1-4x&-2x\\-2x&2x\end{pmatrix}.
$$
Its determinant is $2x(1-6x)$. Both choices obey $1-7x\ge0$. These are feasible scalar data for the stated relaxation only. They are not constructions of Wilson states or evidence for two thermodynamic limits.
