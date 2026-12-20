# Two obstructions to a stable liquid bridge with a handle

Denis Titov · Independent researcher · 20 December 2026 UTC

## 1. Statement

Use the exact [PC-90438 model of Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/3564). The two unit balls have centers $c_\pm=\pm a k$ with $a>1$. Write $X$ for position on the connected embedded constant-mean-curvature surface $\Sigma$ and $N$ for the liquid's outward normal. Write $A=dN$, $H=\operatorname{tr}(A)/2$, $K=\det A$, $S=|\Sigma|$, $W=H^2S$. Each facing wetted disk $D_i$ on its sphere is geodesically convex, with strictly positive inward geodesic curvature and the near pole in its interior. Write $L_i$ for its rim length and $L=L_++L_-$. Along the rim the outer conormal on $\Sigma$ is $\eta=-w$, $w=X-c_i$. The right-angle stability inequality is
$$
 \int_\Sigma |A|^2 f^2\le\int_\Sigma|\nabla f|^2+\int_{\partial\Sigma} f^2
 \quad\text{if}\quad \int_\Sigma f=0.
$$

For arclength parametrizations $\gamma_i$ of the rims define the **chord distortion relative to a circle** by
$$
 C_i=\sup_{0<|s-t|\le L_i/2}
 \frac{(L_i/\pi)\sin(\pi|s-t|/L_i)}{|\gamma_i(s)-\gamma_i(t)|}.
$$
This number is at least one by short chords. It equals one on a circle.

**Theorem.** Every stable bridge of genus one satisfying the question obeys both
$$
 C_+ + C_-> 2+\frac{L}{4\pi},\qquad 1<a<\frac{37}{10}.
$$
In particular it is impossible if every chord on each rim is at least $1/(1+L/(8\pi))$ times its comparison chord, or if the centers are separated by at least 7.4 radii. The exclusions are independent of rotational symmetry. No existence is claimed in the remaining range. The distance cutoff is a certified sufficient exclusion, with no claim of optimality.

[Zhang and Cui, §§3–5 and 8](https://github.com/DelicateNorman/liquid-bridge-genus/blob/ab3bc8ba02e03275f07d89ce5fbe0d5e8092a57b/proof.md) obtain integral bounds, a lower bound on $L$ depending on separation, and exclusions for circular rims or rotational symmetry. We use their curvature estimates and replace the abstract test map in a second stability test by a balanced map of the **physical immersion**. This retains information about the rims. For the separation bound we also use [Topping, Theorem 1.4](https://arxiv.org/pdf/2610.34367) on closed embedded surfaces.

## 2. Preliminary estimates and conventions

Here are the needed facts from the problem note with their arguments. On the unit sphere the polar of a wetted disk, the directions $p$ satisfying $p\cdot w\le0$ throughout, has area $2\pi-L_i$. Indeed a generic great circle meeting the disk interior intersects its boundary twice. Counting with oriented unit normals $p$, the integral of the number of crossings equals four times the length: for a unit-speed spherical arc $w(s)$ the incidence $p\perp w(s)$ has area Jacobian $|p\cdot w'(s)|$ integrated over that circle of normals, giving 4 per unit length. The non-crossing directions are the two opposite polars up to measure zero. This also proves perimeter monotonicity under inclusion of geodesically convex subsets of an open hemisphere, allowing piecewise smooth boundaries.

For a supporting maximum of $p\cdot X$ on the liquid, the interior of a wetted face is impossible since its outward radial normal is $-w$ and gives a strict minimum along the support sphere. A rim maximum requires $p\cdot w\le0$ by the inward conormal direction, and the entire disk then lies in that half-sphere. Thus outside both polars a maximum is interior to $\Sigma$, with $N=p$ and $A$ nonnegative. Ignoring critical values gives $H>0$ and $\int K_+\ge L$. Consequently $0<L<4\pi$ and $W>L$, since equality forces total umbilicity, incompatible with genus one. The geodesic curvature on $\Sigma$ is $-1$, giving $\int K=L-4\pi$ by Gauss–Bonnet for a torus with two disks removed. Thus every sphere-valued map of zero coordinate means satisfies
$$
 4W+8\pi-3L\le\int_\Sigma|dF|^2 .                                    \tag{1}
$$
We will use $W<2\pi+3L/4<5\pi$. To recall the proof, extend the metric across two abstract filling disks. Riemann–Roch on the resulting conformal torus gives a degree-two meromorphic function (allow a pole of order two at a point). Balance its sphere map on $\Sigma$ by a conformal automorphism. Its total energy on the torus is $16\pi$ and both filling disks have positive energy, giving the stated bound by (1).

## 3. An extrinsic stability test

Choose $y\in\mathbb R^3$ and $r>0$ so that the following map to the unit three-sphere has mean zero, where $R=r^2+|X-y|^2$:
$$
 F=\left(2r\frac{X-y}{R},\ 1-\frac{2r^2}{R}\right).
$$
For clarity, start with $y=0,r=1$ and apply the sphere automorphisms
$p\mapsto v+(1-|v|^2)(p+v)/|p+v|^2$ for $|v|<1$. The image measure has no atoms, hence the average extends continuously as the identity on the boundary in the normalized measure. The no-retraction theorem gives a zero. The same balancing argument applies in §2. For $v=(v',v_4)$ put $D=1+|v|^2+2v_4$. Completing the square in the conformal factor yields $y=-2v'/D$, $r=(1-|v|^2)/D$. The resulting map and the displayed $F$ differ by an isometry of the sphere, since on compactified Euclidean space both are diffeomorphisms with identical pullback metric.

Let $S'=\int_\Sigma 4r^2/R^2$ denote the area in this metric. The last coordinate of $F$ gives $\int_\Sigma R^{-1}=S/(2r^2)$. Cauchy–Schwarz and (1) give
$$
 S'\ge S/r^2,\qquad 2S'\ge4W+8\pi-3L.                               \tag{2}
$$
Put $Y=(X-y)/R$, $b=N\cdot Y$, $d_i=|y-c_i|$ and
$$
 T_i=(d_i^2+r^2-1)\int_{\Gamma_i} R^{-1}\,dl,\qquad T=T_++T_-.
$$
Differentiating gives $\operatorname{div}_\Sigma Y^\top=2r^2/R^2+2b^2-2Hb$. At the boundary $2Y\cdot\eta=-1+(d_i^2+r^2-1)/R$. Integration yields
$$
 S'+\int_\Sigma(H-2b)^2=W-L+T .
$$
Combining the inequalities, using $W>L$ and $L<4\pi$, we obtain
$$
 T\ge 4\pi+W-L/2>4\pi+L/2,\qquad T-L>2\pi,\qquad
 S\le r^2(W+T-L).                                                     \tag{3}
$$

## 4. A shape obstruction without numerical calculation

On a rim of length $l=L_i$ put $z=y-c_i$, $D=1+d_i^2+r^2$ and
$$
 \lambda(w)=\frac{\sqrt{D^2-4d_i^2}}{D-2z\cdot w}.
$$
The numerator dominates $d_i^2+r^2-1$ since its square exceeds the square of this quantity by $4r^2$. Thus $T_i\le M=\int\lambda\,ds$. This is a sphere length factor. For instance take $v=-2z/(D+\sqrt{D^2-4d_i^2})$ in the sphere automorphism of §3. Direct subtraction for the images $w^*$ gives
$$
 |w^*(s)-w^*(t)|^2=\lambda(s)\lambda(t)|w(s)-w(t)|^2.
$$
Multiply by $\lambda(s)\lambda(t)$ and integrate. The left side integrates to $2M^2-2|\int \lambda w^*|^2\le2M^2$. On the right the chord bound gives a lower bound
$$
 2\left(\frac{l}{2\pi C_i}\right)^2 (A_0^2-|B|^2),\qquad
 A_0=\int\lambda^2,\quad B=\int \lambda^2 u,\quad
 u(s)=(\cos(2\pi s/l),\sin(2\pi s/l)).
$$
For $\alpha>|\beta|$, $\alpha^2-|\beta|^2=1$ the integral of $1/(\alpha+\beta\cdot u)$ is $l$ by the tangent half-angle substitution. Weighted Cauchy–Schwarz gives $M^2\le l(\alpha A_0+\beta\cdot B)$. The minimum of this last linear expression divided by $l$ is $\sqrt{A_0^2-|B|^2}$, achieved by taking $(\alpha,\beta)$ proportional to $(A_0,-B)$ since $|B|<A_0$. Hence $M\le2\pi C_i$. Summing and applying (3) proves the first assertion.

## 5. A lower bound for the area times mean curvature

For the closed liquid let $h_\Omega(p)=\max_{\overline\Omega}p\cdot X$. We first show
$$
 2\pi(a-1)+L/2\ \le\ \int_{S^2} h_\Omega(p)\,dp\ \le\ HS+\pi L/4 .  \tag{4}
$$
For the upper bound use [Topping's positive-part mean curvature inequality, Theorem 1.4](https://arxiv.org/pdf/2610.34367), whose half integral of the width equals the integral of the support function by $p\mapsto-p$. For a smooth embedded closed surface with outward unit normal, it bounds this quantity above by the integral of the positive part of mean curvature (unit sphere curvature one).

Here is the rounding justification at the two seams. In a tubular neighborhood of each rim take two coordinates given by the inward signed distances to the extended faces, and a third by arclength of nearest projection onto the rim. The liquid occupies the positive quadrant. The coordinate differential along the rim is orthonormal by the right angle. Replace the quadrant corner in these normal coordinates by a scaled smooth convex rounding of size $\epsilon$ tangent to and agreeing with the axes beyond the rounding. For example integrate a unit tangent with angle increasing smoothly from $-\pi/2$ to $0$ and constant near the ends, translating the start and end onto the axes. This removes the corner inside the liquid. On the compact rounded strip, with unscaled arc parameter $s$ of unit speed and rim arclength $l$, the area element is $\epsilon(1+O(\epsilon))\,ds\,dl$. The transverse normal curvature for the outward normal is $\kappa(s)/\epsilon+O(1)$, where $\kappa\ge0$ is the planar turning rate, and the longitudinal contribution is bounded. Indeed the coordinate map has bounded second derivatives, its frame differs from the orthonormal one by $O(\epsilon)$, and the transverse derivatives of position are $\epsilon$ times the mapped tangent and $\epsilon$ times the mapped curvature vector plus $O(\epsilon^2)$, respectively. In the normalized tangent frame the mixed curvature is bounded as well. Thus the positive part contributes $\tfrac12\int\kappa\,ds=\pi/4$ per unit rim length in the limit, including where $\kappa=0$. The smooth pieces contribute $HS$ and zero since the wetted walls have outward mean curvature $-1$. The rounded surfaces are embedded for small $\epsilon$ by the collar construction and compactness. Their support functions converge uniformly. This proves the upper bound.

For the lower bound test the upper wetted disk in directions $p=k\cos\theta+u\sin\theta$, with $u$ a horizontal unit vector and $0\le\theta\le\pi/2$. Write $w=w_h-zk$ on this disk, $z>0$. At fixed azimuth choose a point maximizing $x/z$ with $x=u\cdot w_h$. This maximum is positive by the pole condition. Let $b=\sqrt{x^2+z^2}\le1$, $s=x/b\in(0,1)$. The directions in this meridian seeing some $p\cdot w\ge0$ have $\cos\theta\le s$. Their area integrated over azimuth is $L_+$ by the polar formula of §2, since the entire polar lies in the upper hemisphere. Thus $\int s\,d\arg u=L_+$. The one selected point gives
$$
 \int_0^{\pi/2}\max_{w\in D_+-c_+}(p\cdot w)\sin\theta\,d\theta
 \ge \frac{\pi x}{4}-\frac z2
 =b\left(\frac{\pi s}{4}-\frac{\sqrt{1-s^2}}2\right)
 \ge \frac{s-1}{2}.
$$
For the last step the bracket is at least $(s-1)/2$, and if positive the lower bound follows at once. Add the center contribution $\pi a$ on this hemisphere. Applying the same argument to the lower hemisphere and its own disk gives (4). Since $L<4\pi$ and $\pi/4>1/2$, we have
$$
 HS>\pi(2a-\pi).                                                       \tag{5}
$$

## 6. Upper bound using convexity of each individual contact disk

For $d\ge0$ put
$$
 E(d,r)=\int_0^1
  \frac{[2(d\sqrt{1-x^2}-1)]_+}{d^2+r^2+1-2d\sqrt{1-x^2}}\,dx .
$$
Then
$$
 T_i-L_i\le 2\pi E(d_i,r).                                             \tag{6}
$$
Indeed put $\theta$ equal to spherical distance from the direction $y-c_i$ on the unit support sphere. For $d_i=0$ the assertion is immediate. The exact excess integrand is $2(d_i\cos\theta-1)/(d_i^2+r^2+1-2d_i\cos\theta)$. Its positive part vanishes for $d_i\le1$, and otherwise decreases with $\theta$ wherever positive, within the hemisphere. The length of rim inside any cap of angular radius $u<\pi/2$ is at most $2\pi\sin u$: it is at most the perimeter of the intersection with the wetted disk, which is at most the cap perimeter by §2. One may first take transverse intersections and then take limits. Integrating superlevel sets of the positive part gives (6) by $x=\sin u$.

For each $d$ the function $E(d,r)$ decreases weakly with $r$, and $r^2 E(d,r)$ increases weakly, by inspection of each nonnegative integrand. We use the following uniform estimate at $r_0=719/1000$:
$$
 d_1+d_2\ge37/5\quad\Longrightarrow\quad E(d_1,r_0)+E(d_2,r_0)<1 .       \tag{7}
$$
The certificate below treats the full half-lines including arbitrarily distant centers.

Suppose $a\ge37/10$. The triangle inequality gives the premise of (7). From (3) and (6) we must have $r<r_0$. Using monotonicity of the products, (3), (6) and (7) give
$$
 S\le r^2 W+2\pi r^2\sum_i E(d_i,r)
 < 7\pi r_0^2.
$$
Since $W<5\pi$, this implies $HS=\sqrt{WS}<\pi\sqrt{35}\,r_0$. But (5) gives $HS>\pi(37/5-\pi)>\pi\sqrt{35}\,r_0$, where the last comparison holds even with $22/7$ replacing $\pi$ inside the parentheses. This contradiction proves the separation assertion.

## 7. Reproducible finite certificate for (7)

The short [integer program](check.py) uses no external library or data. Its first mesh has $D=500$, $N=512$, $Q=10^6$, $U=10^8$. For $0\le d<10$ take $i=\lfloor Dd\rfloor$. For $i<D$ set the upper bound to zero. On $j/N\le x\le(j+1)/N$ use
$$
 w_j=\min\left(Q,\,1+\left\lfloor\sqrt{\left\lfloor Q^2(N^2-j^2)/N^2\right\rfloor}\right\rfloor\right).
$$
Then $\sqrt{1-x^2}\le w_j/Q$. In cell $i\ge D$ the numerator is bounded above at the right endpoint of the $d$ interval and this upper cosine, and the denominator below at the left endpoint and this upper cosine, since $d\ge1$. Multiplying both by $D^2Q$ gives the quotient
$$
 \frac{[2D((i+1)w_j-DQ)]_+}
 {(i^2+D^2)Q+r_0^2 D^2Q-2iDw_j} .
$$
The denominator is at least $r_0^2 D^2 Q$. Round each quotient **up** in units $1/U$ and sum over $j$ to get $B_i$, in units $1/(NU)$ for the integral. Cell $10D$ represents the entire tail, bounded by $2/9$ since the integrand there is at most $2/(d-1)$. The tail bound is rounded up too.

Write $M_i=\max_{k\ge i}B_k$ through the tail. For any allowed distance pair the cell indices sum to at least $37D/5-1$ by flooring, also true if one is in the tail. Thus an upper bound on the sum of integrals is
$$
 \frac{\max_i (B_i+M_{\max(0,37D/5-1-i)})}{NU}
 =\frac{50648396992}{51200000000}<1 .
$$
A second mesh uses a different cosine scale and evaluates the two endpoint bounds in a different form. See [both outputs](checks.txt). No discretization of possible surfaces, presumed rim shapes or separation data enters the certificate.
