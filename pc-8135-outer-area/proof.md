# Area at a periodic outer billiard circle can lie on either side of the disk value

**PC-8135.** Both universal assertions fail. Fix coprime $p,q$ with $q\ge5$, $p\ge1$, $q-2p\ge2$. There are smooth strictly convex tables of positive curvature arbitrarily close to the unit disk, each with a rotational invariant circle of least period $q$ and rotation $p/q$, for which
$$
 \beta_\Omega(p/q)-\frac{|\Omega|}{\pi}\tan(\pi p/q)
$$
is strictly negative, zero or strictly positive, as desired. Even in the zero case the table can be chosen nonelliptic. In particular $1/5$ suffices for both questions. We make no classification at $(q-1)/(2q)$ for odd $q$.

[Baranzini, Bialy and Sorrentino, §5.3, Question 1](https://arxiv.org/abs/2509.06915) motivates the problem. We use the **minimum** and signed area normalization in [PC-8135](https://openrsi.foundation/openrsi-physics/commons/p/PC-008135/). The horizontal polygon method for producing periodic circles near a disk is due to [Genin and Tabachnikov, §3, Theorem 2](https://arxiv.org/abs/math/0604388). We give the endpoint argument needed here in support coordinates. The key additional step is to vary the **area of the table** with the **polygon area fixed**.

## 1. Tangent polygons

Set $D=2\pi/q$, $d=pD$, $\alpha=d/2$, $T=\tan\alpha$, $c=\frac12\sec^2\alpha$. Indices are cyclic, in orbit order. Write $n(\theta)=(\cos\theta,\sin\theta)$ and $\tau=n'$. Consecutive lines have equations $n(\theta_i)\cdot X=H_i$. Put $d_i=\theta_{i+1}-\theta_i$ using a lift with $\theta_q=\theta_0+2\pi p$. All gaps are in $(0,\pi)$. On line $i$, in the coordinate along $\tau_i$ from $H_i n_i$, the two intersection coordinates are
$$
 l_i=\frac{H_i\cos d_{i-1}-H_{i-1}}{\sin d_{i-1}},\qquad
 r_i=\frac{H_{i+1}-H_i\cos d_i}{\sin d_i},\qquad m_i=(l_i+r_i)/2 .
$$
The oriented polygon area with multiplicities is
$$
 F=\tfrac12\sum_i H_i(r_i-l_i)=\sum_i G(H_i,H_{i+1},d_i),\qquad
 G(a,b,z)=\frac{2ab-(a^2+b^2)\cos z}{2\sin z}.                 \tag{1}
$$
The first expression sums determinants along its sides. Differentiating gives $F_{H_i}=r_i-l_i$ and $F_{\theta_i}=-(r_i-l_i)m_i$. Thus for prescribed moving angles the system
$$
 H_i'=\theta_i' m_i,\qquad H_i(0)=1                             \tag{2}
$$
keeps $F$ fixed. Take $\theta_i(s)=id+s+\psi_i(s)$, $0\le s\le D$, with small smooth controls supported in the interior. At zero control $H_i=1$, $F=qT$. The system is a smooth linear ODE for $H$.

If $H(D)=\mathbf1$, uniqueness also gives $H=\mathbf1$ near both ends. The angles increase for small controls and cover the normal circle exactly once, by coprimality. End $i$ joins start $i+p^{-1}$ modulo $q$, where the inverse is taken modulo $q$. Consequently $h(\theta_i(s))=H_i(s)$ defines a smooth support function. It is close to $1$ in $C^2$ for small parameters in each smooth finite family below. Thus $h+h''>0$, and the table parametrized by $hn+h'\tau$ has the required curvature. Equation (2) puts its contact at the midpoint of the side, with $l_i<h'(\theta_i)<r_i$. The intersection of lines $i-1,i$ is therefore sent to that of lines $i,i+1$ by the outer map with the table on the left.

With $s$ and $i$ joined in normal order these vertices form a single smooth embedded circle winding once. Indeed they are a $C^1$-small deformation of the vertex circle of the regular star polygon, with strictly increasing polar angle. In coordinate $id+s\bmod 2\pi$ the map adds $d$. This proves invariance and least period.

## 2. Why the common action is the minimum

For completeness use $S(x,y)=G(h(x),h(y),y-x)$ on $0<y-x<\pi$. Let $r,l$ be the coordinates of this intersection on the first and second lines respectively. Strict convexity gives $r>h'(x)$ and $l<h'(y)$ (also by integrating $h+h''>0$ against the sine kernel). Then
$$
 S_x=h'(x)r-(h(x)^2+r^2)/2,\qquad
 S_{xy}=(h'(x)-r)\frac{h'(y)-l}{\sin(y-x)}<0.
$$
Write $f$ for the increasing lift sending a contact angle to the next on our circle, so $f^q(x)=x+2\pi p$. Choose a primitive $W$ with
$W'(x)=S_y(f^{-1}x,x)=-S_x(x,f(x))$, by stationarity from (2). Its derivative is periodic. For fixed $x$,
$$
 \partial_y\{S(x,y)-W(y)+W(x)\}=S_y(x,y)-S_y(f^{-1}y,y)
$$
is negative for $y<f(x)$ and positive for $y>f(x)$ by the mixed derivative. The minimum along the graph is constant, say $K$, since the derivative along the graph is zero. Hence
$S(x,y)\ge K+W(y)-W(x)$.
The terms in $W$ telescope. Any configuration of the same rotation has mean action at least $K+p(W(2\pi)-W(0))/q$, attained by our circle. This works also for limiting means since $W$ differs from a linear function by a bounded periodic one. For actual orbits, summing $S$ or signed side areas gives the same means by (1) (for open strings the difference is an endpoint coboundary, bounded on compact invariant sets). Even for a finite liminf along a noncompact orbit this error causes no loss. The vertex increments in *radius* are bounded by twice the maximum contact norm by the midpoint rule. For the starting vertex $X_i$ on side $i$ we have $H_i(r_i-l_i)/2\ge c_0 |X_i|-C_0$, with $c_0>0$, since the contact is the midpoint, the contact norm is bounded and $H_i$ is bounded away from zero. Thus when $n$ side areas sum to $O(n)$, the last radius is $O(\sqrt n)$ by summing backwards. The endpoint term $[H_n l_n-H_0l_0]/2$ is then $o(n)$. The contact and vertex angles have bounded lift difference since $H_i>0$. Indeed the starting and ending vertex arguments relative to the contact normal are in $(-\pi/2,\pi/2)$ and increase along the side. At a shared vertex the two choices of lift coincide since the normal increment is in $(0,\pi)$. In particular the periodic minimum is
$$
 \beta_\Omega(p/q)=T.                                           \tag{3}
$$

## 3. Exact closure with prescribed first variation

Use Euclidean vector norms and write $(\nabla v)_i=v_{i+1}-v_i$. Put
$$
 (Lv)_i=2v_i-v_{i-1}-v_{i+1},\qquad
 (Bv)_i=(v_{i+1}-v_{i-1})/(2\sin d).
$$
Here $L=\nabla^*\nabla$ and $B$ is skew. The first variations $u$ of $H$ and $\phi$ of $\psi$ satisfy
$$
 u'=Bu-\tfrac c2 L\phi,\quad u(0)=0.                            \tag{4}
$$
Indeed at $H=\mathbf1$ the midpoint is half the difference of the two neighboring half-angle tangents. Let $E=\mathbf1^\perp$. **Every** $E$-valued smooth $u$ supported inside $(0,D)$ occurs to first order in an exactly closed family. Set $\phi=(2/c)L_E^{-1}(Bu-u')$. This gives the prescribed $u$ and zero first endpoint change.

For the nonlinear correction, the derivative of the endpoint projected on $E$, acting on an extra control $\chi$, is
$$
 -\tfrac c2\int_0^D e^{(D-s)B} L\chi(s)\,ds .
$$
It maps onto $E$. For $v\in E$ take $\chi=-(2/c)L_E^{-1}e^{-(D-s)B}v\,\eta(s)$ with a smooth interior bump of integral one. Choose these controls for a basis. Given any finite list of $u$'s use their controls with free parameters, plus a linear combination of the extra controls. The ordinary implicit function theorem solves the projected endpoint equation with extra coefficients vanishing to second order. A final common value $h_*$ must satisfy $qTh_*^2=qT$ by (1), so $h_*=1$ near the disk. There is no scalar endpoint error. All controls vanish on common end neighborhoods.

## 4. Second variation of the table

For one direction write $H=\mathbf1+\epsilon u+\epsilon^2w+O(\epsilon^3)$ and $\psi=\epsilon\phi+O(\epsilon^2)$. In (1) use
$$
 G(a,b,z)=\tfrac12(a^2+b^2)\tan(z/2)-(a-b)^2/(2\sin z).
$$
The derivatives of $\tan(z/2)$ at $d$ are $c$ and $Tc$. The second order angular correction telescopes. The coefficient of $\epsilon^2$ in $F=qT$ gives pointwise
$$
 2T\sum_i w_i+T\|u\|^2-\frac{\|\nabla u\|^2}{2\sin d}
 -2T\langle Bu,\phi\rangle+\frac{Tc}2\|\nabla\phi\|^2=0.         \tag{5}
$$
Here the mixed term is $c\sum_i(u_i+u_{i+1})(\phi_{i+1}-\phi_i)$ and $c\sin d=T$.

The table area is
$$
 A=\tfrac12\int_0^{2\pi}(h^2-h'^2)\,dx
 =\tfrac12\int_0^D\sum_i\left(H_i^2\theta_i'-\frac{(H_i')^2}{\theta_i'}\right)ds .
$$
The linear term vanishes since $\sum u_i=0$ and the angular changes vanish at the endpoints. Integrating the mixed term by parts, the quadratic coefficient is the integral of
$\sum_i w_i+\|u\|^2/2-\langle u',\phi\rangle-\|u'\|^2/2$.
Substitute (5) and (4) to obtain
$$
 A=\pi+\epsilon^2 Q(u)+O(\epsilon^3),\qquad
 Q(u)=\int_0^D\left[\frac{\|\nabla u\|^2}{4T\sin d}
 -\frac{\|u'\|^2}{2}+\frac c4\|\nabla\phi\|^2\right]ds .         \tag{6}
$$
Thus the exact endpoint correction has been accounted for without computing $w$.

Take $u(s)=v g(s)$ with $v$ a real unit eigenvector of $L$ at $\lambda_j=4\sin^2(\pi j/q)$, $1\le j\le q/2$, and $g$ a smooth interior bump. Since $B$ commutes with $L$ and $\langle v,Bv\rangle=0$,
$$
 Q(vg)=\left(\frac{\lambda_j}{4T\sin d}+\frac{\|Bv\|^2}{c\lambda_j}\right)\int g^2
 +\frac12\left(\frac{\cos^2\alpha}{\sin^2(\pi j/q)}-1\right)\int (g')^2 .  \tag{7}
$$
For $j=1$ the derivative coefficient is nonnegative because $p+1\le q/2$. The first coefficient is strictly positive, including in the borderline case. For $j=\lfloor q/2\rfloor$ the derivative coefficient is strictly negative because $p\ge1$. Take a narrow bump, for which $\int (g')^2/\int g^2$ is arbitrarily large. This gives opposite signs.

Use these two independent variations together in §3. On a small parameter circle of radius $\epsilon$ the two positive coordinate axes give table areas above and below $\pi$. A point between them has area exactly $\pi$. For all small nonzero parameter vectors in this family the support is nonconstant, since its differential at zero maps the two coordinates to independent functions (the base support is constant, so changes of angle do not affect the differential). This injective linear map has a positive minimum norm on the unit circle. The support also equals one on an open arc. An ellipse with such an arc must be the unit circle, by analyticity. Thus the equality example is nonelliptic. By (3) the difference asked about is $T(1-A/\pi)$, which proves all three claims. Each table is constructed for one prescribed rotation.
