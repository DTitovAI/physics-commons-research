# Residual at the reference polygon, including the infinite tip range

Use the notation of [the main proof](proof.md) at the central parameter only. The letter $K$ in this appendix denotes the polygon. This is a separate test from the derivative comparison. It bounds the central residual even where a single angular grid could miss an entire neighbourhood. The finite part is [polygon.py](polygon.py), using Arb real balls through python-flint.

## 1. Formula and geometric constants

Let $K$ be the star-shaped polygon in the proof, $T=(1,0)$,
$$
 V(X)=\int_K\log |X-Y|\,dY,\quad p=V_x(T),\quad
 A(X)=V(X)-V(T)-p(|X|^2-1)/2.
$$
For $X=e^{(-z+i d)/3}$ with $z\ge0$ we have $F(d,z;H)=9A(X)$. To see the normalization, start with the unit disk. Its potential difference from $T$ is $\pi(|X|^2-1)/2$. Subtract the missing part. Change variables to angle $y/3$ and radius $e^{-s/3}$ in each of three sectors. The Jacobian is $e^{-2s/3}/9$. Summing logarithms by the difference-of-cubes identity yields the difference
$$
 \log\frac{|e^{-z+i d}-e^{-s+iy}|}{|1-e^{-s+iy}|}
 =\tfrac12\log\frac{D(z-s,d-y)}{D(s,y)}-z/2.
$$
Folding in $y$ gives (2) up to a multiple of $Q(z)$. Both expressions have zero $z$ derivative at $d=z=0$, so this multiple is zero.

For a counterclockwise edge from $U$ to $U+b$, outward normal times length $N=(b_y,-b_x)$, put $J=\int_0^1\log |U-X+tb|\,dt$. The divergence theorem gives
$$
 2V(X)=\sum (U-X)\cdot N\, J-|K|,\qquad p=-\sum N_x J(T).
$$
The singularities can be removed by small circles and passage to the limit. Writing $u=U-X$, $C=u\cdot N$, the real part of the complex logarithmic primitive gives
$$
 J=\log|u+b|+\frac{u\cdot b}{|b|^2}\log\frac{|u+b|}{|u|}
 +\frac{C}{|b|^2}\operatorname{atan2}(C,|u|^2+u\cdot b)-1 .
$$
At either endpoint use $\log|b|-1$. Inside the evaluation edge its coefficient in $2V$ is zero. All evaluations of $p$ use the tip as a vertex. Reflection gives $\nabla V(T)=(p,0)$.

In the following paragraph $J$ again denotes the linear height interpolant. The radial chord equation makes $e^{H/3}$ a positive linear combination of $\sin((d_{i+1}-d)/3)$ and $\sin((d-d_i)/3)$ there. It follows that $H''=-(1+H'^2)/3$. The segment slope test below gives $|H''|<1$. If $\Delta=d_{i+1}-d_i$ and $t=(d-d_i)/\Delta$, this yields $0\le H-J\le t(1-t)\Delta^2/2$. From $h_i+w_i<1.11d_i$ for positive nodes and $\Delta<0.038$, one gets $H+w\le1.13d$. The sharper curvature bound $(1+((h_{i+1}-h_i)/\Delta+\Delta)^2)/3$ follows by the mean value theorem. The program checks this bound times $\Delta^2/8$ against $0.007$ times the smaller width, using $w_1/4$ on the first segment where $w=t w_1$. Together with the nodal inequalities this gives all elementary band bounds in Section 1. On the first segment $1.036<h_1/d_1<1.0363$ and $0.070<w_1/d_1<0.0715$, as checked in signed.cpp.

The program checks positive angular orientation, $|H'|<1.2$, radius above $0.56$, edge lengths below $0.025$ and $0<p<4$. For the derivative bound compare the dot and cross products with the segment direction at the endpoints. The cross product is constant and the dot product affine. The squared radius is at least the lesser squared endpoint radius minus one fourth the squared edge length. Arclength per unit of the extended angle $d$ is below $0.53$ since the radius is at most one. Two points with shorter extended angular separation $v\le3\pi$ have distance at least $2(0.56)\sin(v/6)>0.118v$ for $v>0$.

## 2. From evaluated points to entire chords

Consider a straight subedge of length $l$, with relative arclength $t\in(0,1)$. A disk about its point of radius $\delta=l\min(t,1-t)/5$ meets no other edge: the angular distance to any such edge is at least $l\min(t,1-t)/0.53$. Inside that disk the domain is a half disk. The tangential second derivative of $V$ from the local half disk is $\pi/2$ at its centre. One way to see this is to reflect in the line, use the potential of the whole disk, and differentiate along the diameter with the local disk held fixed. In the remaining annulus each radial logarithmic increment contributes in absolute value at most two to this derivative, since both the positive and negative parts of $\cos(2\theta)$ integrate to two. The outer radius two suffices. Thus the tangential second derivative of $A$ is bounded in absolute value by $6+2\log(10/l)-2\log\min(t,1-t)$.

The error of linear interpolation of $9A$ is bounded by
$$
                 \frac{9l^2}{8}\big(12+2\log(10/l)\big).
$$
Indeed the Dirichlet Green kernel of the unit interval integrates to at most $1/8$ and is at most $\min(t,1-t)$ in the integration variable. The integral of the latter times $-2\log\min(t,1-t)$ is less than $6/8$. The estimate holds up to a vertex by continuity. Use the rows $(i,k_i)$ from [gaps.txt](gaps.txt), with $p_i=k_i/10^9$. Subdivide until this error plus **each** absolute endpoint value is below $p_i d_{\rm low}^2$ with the constant for the parent edge. Use its lower angular endpoint or, on the very first edge, the actual lower angle of the subedge. This verifies $|F_{a_0}(d,H(d);H)|<p_i d^2$ from $d_*$ to $\pi$. Each subdivision uses straight chords of the original polygon.

## 3. From the last test point all the way to the tip

Let $X=T+r e$ on the first edge of length $l_0$, $|e|=1$. Let $r_*$ correspond to $d_*$. The test gives $0.00097<r_*/l_0<0.00098$, $l_0/d_1<0.482$, $|9A(X_*)|<0.26d_*^2$ and $0.693<e_y<0.700$, $e_x<0$. For $0<r\le r_*$, $0.47<r/d<0.482$ follows from
$$
 r=\sin(d/3)/(e_y\cos(d/3)-e_x\sin(d/3)).
$$
The dot product $c$ of the two unit rays leaving the tip satisfies $|c|<0.037$.

Write $A''(r)$ for the derivative twice along the edge. In the boundary formula for the gradient, the evaluation edge has zero tangential component. On the opposite incident edge the projected gradient derivative is, up to a constant of magnitude at most one,
$$
 J_1(r)=\int_0^{l_0/r}(1-cs)/(1+s^2-2cs)\,ds .
$$
Its derivative with respect to $\log r$ has magnitude at most $(0.037+0.00098)/(1-2(0.037)(0.00098))<0.039$. On the other edges the change in this second derivative between any two such radii is below $0.04$. Indeed for extended angular distance $v\ge d_1$ from the tip, distance to the displaced observation point is at least $0.117v$. The derivative of the projected gradient kernel has norm at most the inverse squared distance. Integration on the two sides gives the bound $2(0.53)r_*/(0.117^2d_1)<0.04$. The quadratic rotation term is constant after two derivatives.

Since $A(T)=0$ and $\nabla A(T)=0$, subtract the integral expressions for $A(T+r e)/r^2$ and $A(T+r_*e)/r_*^2$ using weight $1-t$ and arguments $rt,r_*t$. The bound on the difference is $(0.04+0.039\log(r_*/r))/2$. The derivatives used are integrable to the endpoint by these same bounds. Thus
$$
 9|A(T+r e)|/d^2
 <0.33+0.042\log(d_*/d).
$$
This proves the remaining centre inequality without extrapolating a sampled residual.
