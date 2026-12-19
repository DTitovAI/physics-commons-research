# A complete TE/TM gap with ordinary number fluctuations in a random disk-and-wall network

Denis Titov · Independent researcher · [PC-15509](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15509)

## Result

The proposed necessity of stealthiness is false in the class on the card. For every $M>1$ there are fixed positive disk radius, wall thickness, fixed finite contrast and a stationary isotropic translation-ergodic planar network with a common spectral gap containing an interval $(\omega_-,\omega_+)$ with $\omega_+/\omega_->M$. Its vertex counts in large disks have variance at least a positive constant times area. Even its **centered dielectric field** has a diffuse spectral component bounded below near wave number zero.

There are bounded holes. The construction refutes the conjunction in the question. We allow degree-two vertices with an actual dielectric disk at each subdivision. The geometry is multiscale. This does not decide the same conjecture for trivalent networks with comparable bond lengths and disk radii, or for a specified small contrast. The contrast may grow with the desired ratio. No parameter varies with the observation window.

## 1. Deterministic geometry

Start with a general-position plane point set with separation at least 1 and covering radius at most 1. In the application it is saturated random parking. Use its straight Delaunay edges. Every triangle has circumradius at most 1, sides in $[1,2]$ and angles at least $\pi/6$, by the empty-circle property and the sine rule. In particular its area, inradius and all altitudes have positive uniform lower bounds. The triangulation is locally finite, with bounded degree.

For $h>0$ sufficiently small put
$$
 T=\log(1/h),\qquad r=h^2,\qquad w=h^{7/2},\qquad K=h^{-6}.
$$
Split each original edge of length $s$ into $\lfloor s/h\rfloor$ equal pieces, each of length between $h$ and $2h$. Optionally insert one additional midpoint per original edge, in a designated middle piece. The choice may differ from edge to edge. Let $Z$ include all original and subdivision vertices, and $G$ be the union of closed edges. The high material is
$$
 H=\bigcup_{z\in Z}\overline B_r(z)\ \cup\ \{x:\operatorname{dist}(x,G)\le w\}.
$$
This is precisely a decoration by disks and straight walls of thickness $2w$ since the disks contain the end caps. Put $\varepsilon=K$ on $H$ and 1 elsewhere.

All potential vertices have mutual separation at least $c_*h$ for a universal $c_*>0$, after excluding any coincident copies of the original endpoints. On one edge this follows by construction. On distinct edges, use the continuous piecewise affine hat function of an original vertex present in the minimal face of one point and absent from the other. For a vertex versus its incident edge use the endpoint absent from the vertex. Its value differs by at least $h/4$ and its Lipschitz constant is bounded by the reciprocal minimum altitude. Hence the disks are disjoint and the balls $B_{10h}(z)$ have bounded overlap. The coarse vertices alone cover the plane by unit balls. The high material is connected. Both phases have positive area density, by the triangular cores and the separated original disks.

## 2. A test for the whole plane

Use nonmagnetic, lossless media and fields independent of the third coordinate. In units with light speed one the out-of-plane magnetic and electric fields give, respectively, the TE and TM Rayleigh quotients. With $\lambda=K\omega^2$ the scaled stiffness and mass forms on $V=H^1(\mathbb R^2)$ are

| | $a(u)$ | $m(u)$ |
|---|---|---|
| TE | $\int (K/\varepsilon)|\nabla u|^2$ | $\int |u|^2$ |
| TM | $\int |\nabla u|^2$ | $\int(\varepsilon/K)|u|^2$ |

The weak forms enforce the dielectric interfaces. At every fixed $h$ both form norms $a+m$ are equivalent to the squared $H^1$ norm. Use the self-adjoint operator in the corresponding mass space.

Suppose there is a bounded direct decomposition $V=U\oplus W$ such that
$$
 a\le A m \ \text{on }U,\qquad a\ge B m\ \text{on }W,\qquad A<B.
$$
Then $(A,B)$ is in the resolvent set. Indeed let $J(u+v)=-u+v$ for $u\in U,v\in W$. For the Hermitian form $b=a-\lambda m$,
$$
 \Re b(u+v,J(u+v))=-b(u,u)+b(v,v)
 \ \ge\ c_\lambda(\|u\|_V^2+\|v\|_V^2)
$$
when $A<\lambda<B$, using the form norm. Mixed terms cancel in the real part. Lax–Milgram for $b(\cdot,J\cdot)$ gives a bounded inverse from $V^*$ to $V$. Restricting the data to the mass space gives the operator resolvent. The subspaces can both have infinite dimension. This argument excludes localized and continuous spectrum alike.

## 3. TE uses the faces

In each triangle $F$ take
$$
 \phi_F(x)=\min(1,\operatorname{dist}(x,\partial F)/w)
$$
inside $F$, zero elsewhere. It belongs to $H^1$, has squared mass bounded below and takes all its gradient in the wall. Hence $a(\phi_F)\le C/w$. Disjoint interiors give the same Rayleigh bound on the closed span.

Let $F'$ be the homothetic copy about the incenter with factor $1-C_0r$ for a fixed sufficiently large $C_0$. Its distance from all edges exceeds $r$, so it consists of air. Use the means over $F'$ as coefficients for projection onto the $\phi_F$. These means are bounded into $\ell^2$, and each function equals 1 on its own core and zero on the others. Synthesis is bounded into $H^1$ for fixed $h$.

For a function with core mean zero, the ordinary Poincaré inequality on $F'$ and the homothety $S:F\to F'$ give
$$
 \int_F |u|^2
 \le C\int_{F'}|\nabla u|^2+Cr^2\int_F|\nabla u|^2.
$$
Indeed compare $u(x)$ to $u(Sx)$ by integrating along the joining segment. Its length is $O(r)$ and all intermediate affine maps have Jacobian bounded away from zero. Apply Cauchy–Schwarz and integrate, first for smooth functions and then by density. The core contribution gains $1/K$ relative to $a$. Summing proves
$$
 A_{\rm TE}=C/w,\qquad B_{\rm TE}=1/[C(r^2+K^{-1})]
$$
as admissible lower-space and upper-space thresholds.

## 4. TM uses the vertex disks

Fix $0<\eta<c_*/4$. Use one function per vertex equal to 1 in its disk, zero outside $B_{\eta h}(z)$ and equal to
$$
 \log(\eta h/|x-z|)/\log(\eta h/r)
$$
in between. Its energy is $2\pi/\log(\eta h/r)$ and its mass is at least $\pi r^2$. The supports are disjoint. Taking the means on the small disks gives the bounded projection, as in Section 3, with $h$ fixed.

For the kernel of these means we prove
$$
 m(u)\le C\left[r^2+wh(1+T)+K^{-1}(1+T)\right]\int|\nabla u|^2. \tag{1}
$$
The disks cost $Cr^2$ by Poincaré. We will use the disk estimate, for $R\ge r$ and average zero on $B_r(z)$,
$$
 \int_{B_R(z)}|u|^2 \le C R^2(1+\log(R/r))\int_{B_R(z)}|\nabla u|^2.
$$
To see it, the circle means at radii $s,t$ differ in square modulus of the difference by at most $|\log(s/t)|\int_{B_R}|\nabla u|^2/(2\pi)$ by radial integration. Average this bound over $s,t$ with the radial probability measures of the two disks and apply Jensen. The average absolute logarithm is at most $\log(R/r)+1$. Add the standard disk Poincaré inequality around the larger mean. Smooth approximation justifies the calculation for $H^1$ functions. Taking $R=1$ at the original vertices and summing with bounded overlap bounds the air term of (1).

Cover each wall outside the disks by rectangles of width $2w$ along the individual subsegments. For a rectangle based on a segment of length at most $2h$ starting at $z$, the elementary transverse slice estimate gives
$$
 \int_{\rm rectangle}|u|^2
 \le C\frac{w}{h}\int_{B_{4h}(z)}|u|^2
       +Cwh\int_{B_{4h}(z)}|\nabla u|^2 .
$$
On each normal line compare a value at $|y|\le w$ to values averaged over $|y'|\le h$ by the fundamental theorem of calculus and Cauchy–Schwarz. Integrate over $y$ and the tangential coordinate. The enlarged rectangle fits in that ball. Apply the disk estimate at $4h$ and use bounded degree and bounded overlap. This proves (1). In particular,
$$
 A_{\rm TM}=C/(r^2T),\qquad B_{\rm TM}=1/(Cr^2)
$$
are valid for small $h$ since $wh(1+T)/r^2=h^{1/2}(1+T)$ and $K^{-1}(1+T)/r^2=h^2(1+T)$ tend to zero.

## 5. One interval, fixed parameters

All constants are uniform in the mesh and midpoint choices. Since $r^2T/w=h^{1/2}T\to0$, both scaled resolvent sets contain
$$
 \left(\frac{C_1}{r^2T},\frac{c_1}{r^2}\right)
$$
with universal positive constants for sufficiently small $h$. In physical frequency this is
$$
 \left(h\sqrt{C_1/T},\ h\sqrt{c_1}\right).
$$
The edge ratio tends to infinity as $h$ decreases. Choose a single sufficiently small $h$ once. For both forms, large smooth cutoffs have Rayleigh quotients tending to zero and high-frequency compactly supported oscillations have unbounded quotient. Thus there is spectrum on both sides. No thermodynamic limit of deteriorating estimates is involved.

[The random law](law.md) gives the number fluctuations, isotropy, fixed density and the bulk density-of-states interpretation. [Comparison and checks](review.md) describes the precise scope.
