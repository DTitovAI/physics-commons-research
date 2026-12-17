# The antipodal–trine bound for all qubit POVMs

Denis Titov · Independent researcher · [PC-280](https://openrsi.foundation/openrsi-physics/#commons/p/PC-280)

## 1. Statement

I prove [Goel, Conjecture 7.5, v1](https://hexagonmath.org/pdf/2612.01720v1#page=24). Use
$$
 d=\sqrt3/2,\qquad b=d+1/4,\qquad C=b+1/2=d(b+3/4),
 \quad U(R)=CR/(R+b).
$$
For every $0.55\le R\le0.70$, the one-sided inclusion (6.1) of that paper holds at $v=U(R)$ with odds $b/R$ for **any** finite-outcome qubit POVM. Consequently a projective model for the two-qubit Werner state at $R=0.6888$ gives a model for arbitrary finite POVMs at both sites through $U(U(R))>0.5751923676$. This is the optimum for this two-step inclusion. The true threshold might be higher. Whether it equals the projective threshold remains open here.

I use the moment formulation of [Chen, #780](https://github.com/OpenRSI-Foundation/physics-commons/issues/780) and [Goel, Sections 6.1–6.5](https://hexagonmath.org/pdf/2612.01720v1#page=17), including Goel's nearest face, height bounds, trine test and affine edge allocation. My additions are an azimuth-dependent polar cutoff, a transfer from the fourth site to the binary support, and a uniform certificate up to the sharp ceiling. The argument below includes the reductions so that it can be checked independently.

## 2. Support formulation

Write the effects as $a_i I+u_i'\cdot\sigma$, with $|u_i'|\le a_i$, $\sum a_i=1$ and $\sum u_i'=0$. For a uniform unit vector $X$ in three dimensions, let $\mathcal H$ be the arrays $(\mathbb Ef_i,\mathbb E X f_i)_i$ for measurable probability vectors $f(X)$. Let $\mathcal P_R$ be the convex hull of arrays assigning weights $1/2$ and vectors $\pm Rn/2$ to two labels for a unit axis $n$, allowing the two labels to coincide. These sets are compact and convex by weak-star compactness of the probability kernels and ordinary compactness respectively. We want
$$
 ((a_i,v u_i'))_i\in\frac{\mathcal H+(b/R)\mathcal P_R}{1+b/R}.             \tag{1}
$$
The Werner probability against effect $c_j I+w_j\cdot\sigma$ is $a_i c_j-v u_i'\cdot w_j$. The first branch uses Bob's Born probabilities $c_j-X\cdot w_j$. In the second, use the assumed binary-versus-Bob model on the finite union of axes in the convex decompositions for all Alice settings, then relabel. The setting-independent branch odds produce (1)'s probabilities including the marginals. Apply this first to one side with the other binary, then to the other side with the first unrestricted. This works for finite lists, including settings with different numbers of outcomes. Adding independent noise handles smaller visibilities.

Test with scalars $t_i$ and vectors $w_i'$ on Alice's labels. The target functional is at most $\min_y\max_i(t_i+v|w_i'-y|)$, via $\sum u_i'=0$. Subtract this minimum from the scalars and the minimizing center from the vectors. This shifts the target and normalized support equally. Retain only maximizing indices for a lower bound on both resource supports. A zero active vector suffices by always outputting its label. Otherwise the remaining pairs are $(-v r_i,r_i u_i)$ with $r_i>0$, $|u_i|=1$. Their directions surround zero, as a separating plane would give a descent direction. Retain a minimal surrounding set, of size two to four by Carathéodory. Set
$$
 k=v/R=(C-v)/b,\quad
 H=\mathbb E\max_i r_i(u_i\cdot X-v),\qquad
 P=\tfrac12\max_{i,j}\{|r_i u_i-r_j u_j|-k(r_i+r_j)\}.
$$
We need $H+bP\ge0$. Here $P$ is Goel's binary test divided by $R$. Throughout $0.533\le v\le0.623$ and $d<k<0.971$. An antipodal pair suffices by assigning hemispheres, since $v+bk=C$. The two test families with unit radii, antipodal axes and an equatorial regular trine, also show optimality. The target value $v$ is attained by equal-weight rank-one effects along the respective directions. The two right-hand support pairs before mixing are $(1/2,R)$ and $(3d/4,Rd)$, by direct spherical integration. As $1/2<R<3/4$, the largest possible minimum over mixing weights is at their intersection, at odds $b/R$. Monotonicity of resource sets in $R$ gives the corresponding nested upper ceiling.

## 3. Geometry and fourth-site contribution

For a tetrahedron take the closest face plane to zero, write it as $z=h$, put $r=\sqrt{1-h^2}$, and put the opposite vertex at $(\sqrt{1-a^2},0,-a)$ with $a>0$. The closed ball of radius $h$ about zero lies in the tetrahedron. Each barycentric weight of zero is at least $h/(1+h)$ by the face-distance formula, so $0<h\le1/3$. The face circumcenter lies inside the triangle by tangency. For each edge $e=ij$ the opposite face angle is $\pi x_e$, so $\sum x_e=1$ and the half length is $l_e=r\sin(\pi x_e)$. A minimal balanced triple uses $h=0,r=1$, without a fourth site.

We use Goel's bounds
$$
 a\ge a_0=3h-4h^3,\qquad
 x_e\le \frac12-\frac{2h^2}{\pi(1-2h^2)}.                            \tag{2}
$$
Indeed project horizontally onto any unit direction, bounding the face projections by $D>0$ and writing the fourth projection as $p$. The projected triangle lies below the line $(a+h)y+(p-D)z=aD+hp$ in the sense of the $\le$ inequality. Maximizing on the inscribed disk, squaring and dividing by $a+h$ gives
$(a-h)D^2+2hpD\ge h^2(a+h)$.
First set $D=r,p=-\sqrt{1-a^2}$. With $\theta=\arcsin h,\gamma=\arcsin a$ this gives $\sin(\gamma-2\theta)\ge\sin\theta$, hence $\gamma\ge3\theta$. Next project towards a face edge, so $D=r\cos(\pi x_e)$, and replace $p$ by $\sqrt{1-a^2}$. Solving gives $D\ge h\tan((\theta+\gamma)/2)\ge h\tan(2\theta)$. Use $\arcsin y\ge y$ to get (2).

One of the first three directions has $u_i\cdot u_4\le-h$ by testing the inscribed ball in direction $-u_4$. Project $r_4 u_4-r_i u_i$ onto a unit vector with component $-k$ along $u_i$ and remaining component parallel to the orthogonal part of $u_4$. For $c=-u_i\cdot u_4\ge h$ this gives
$$
 2P\ge r_4(kc+\sqrt{1-k^2}\sqrt{1-c^2}-k)\ge-r_4 D_4,\quad
 D_4=k(1-h)-r\sqrt{1-k^2}.                                             \tag{3}
$$
The concave function of $c$ has its minimum at an endpoint of $[h,1]$, and $D_4>0$ since $2k^2>1+h$. Thus if the fourth site's integrated payoff per unit radius is at least $\eta D_4/2$, it pays for replacing $bP$ by $(b-\eta)P$ in a sufficient condition, even if $P<0$.

## 4. A sector with a deeper cap

Use azimuth $\phi\in[-\pi,\pi]$ and $y=(1+z)/2$ uniform on $[0,1]$, independently. For numbers $0\le q\le t\le1/2$ and $0\le f\le1$, assign to the fourth site the region below $y=q$, deepened to $y=t$ when $|\phi|\le\pi f$. Elsewhere choose the closest face direction in azimuth. Put
$$
 S(q)=\int_0^q 2\sqrt{y(1-y)}\,dy,\quad W(q)=q(v+h(1-q)),\quad
 A=1/4-S(q)/\pi,\quad w=v-W(q).
$$
The fourth site's integrated coefficient is
$$
 T(a)=q[a(1-q)-v]+f(t-q)[a(1-t-q)-v]+
 \sqrt{1-a^2}\frac{\sin(\pi f)}{\pi}[S(t)-S(q)].                        \tag{4}
$$
It is concave in $a$. Our parameters satisfy
$$
 W(t)-W(q)\ge r[S(t)-S(q)],\qquad
 \min(T(a_0),T(1))\ge\eta D_4/2.                                      \tag{5}
$$
Deepening cannot cost any face label in azimuth-integrated payoff: on each affected longitude at angle $\delta$ from its assigned label the removed coefficient is $r\cos\delta[S(t)-S(q)]-[W(t)-W(q)]\le0$. Thus the remaining face contribution is bounded below by the one for the uniform cap $q$. Integrate each half gap of azimuth length $\pi x_e$ starting at its site, using $S(1)=\pi/4$. With $\beta=b-\eta$ we get
$$
 H+bP\ \ge\ \sum_{e=ij}\frac{r_i+r_j}{2}(A l_e-w x_e)+\beta P.          \tag{6}
$$
For $h=0$ take $q=t=f=\eta=0$.

## 5. Allocation at the sharp value

Write $s=rd$, $c_0=A+\beta/3$. In addition to (5) our certificate imposes $0\le\eta\le1/4$, with $\eta=0$ for $h<1/4$, and
$$
 3c_0s\ge w+\beta k,\qquad
 \left(\frac{r\pi}{2}-\frac w{c_0}\right)
 \left(\frac12+\frac{6h^2}{\pi(1-2h^2)}\right)\ge3(k-s).                \tag{7}
$$
For a single edge put $l=r\sin(\pi x)$, $z=x-1/3$, $D=(c_0r\pi/2-w)/(k-s)>0$ and $p=\beta/3+Dz$. The surplus
$$
 A l-wx+p(l-k)=c_0s-(w+\beta k)/3+(c_0+Dz)(l-s)-c_0 r\pi z/2
$$
is nonnegative. If $c_0+Dz\le0$ this is immediate. Otherwise use
$l-s\ge r(\pi/2)z(1-3z)$.
This follows by expanding the sine of a sum, using $\cos u\ge1-u^2/2$, $\sin u\ge u-u^3/6$ for positive $u$ and $\sin u\ge u$ for negative $u$, and $\pi d+\pi^2/36<3$. The residual is bounded below by $r(\pi/2) z^2[D(1-3z)-3c_0]$, nonnegative by (2),(7). Clipping negative $p$ to zero preserves the bound, since then $x<1/3$ and $l<k$.

For every edge $P\ge(r_i+r_j)(l-k)/2$ by squaring the norm inequality. If all edges have $l\le k$, clipped allocations sum to at least $\beta$ and can be decreased to total $\beta$. This proves (6) is nonnegative.

If any $l>k$, then $P\ge0$. For $h\ge1/4$, assign the full spherical Voronoi cells instead. Each cell is contained in $u_i\cdot X\ge h$ and along a meridian from its site occupies an initial interval by geodesic convexity. Its interval mean projection is at least $(1+h)/2\ge0.625>v$, giving $H\ge0$. For $h<1/4$ use $\beta=b$. All edges with $l\le k$ allow zero allocation. Each edge with $l>k$ has $x>1/3$ and allows $b/2$. Indeed the concave function $(A+b/2)r\sin(\pi x)-wx-bk/2$ is nonnegative at $l=k$ by the preceding clipped estimate. It is nonnegative at $x=1/2$ by the identity
$$
 (2A+b)r-w-bk=(3A+b)s-w-bk+(3d-2)rS(q)/\pi\ge0,
$$
which uses $C=(3/4+b)d=1/2+b$. There are at most two such edges. Unused weight can go to a long edge. This proves the claim in every case.

The [parameter proof](parameters.md) establishes (5) and (7) for the entire rectangle. The [binary starting value](input.md) supplies the numerical specialization.
