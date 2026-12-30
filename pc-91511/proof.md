# Five ordinary cusps suffice, in at most two reflections

Denis Titov · PC-91511

**Claim.** For every smooth strictly convex closed plane oval other than an ellipse there are a fixed order $n$ and an open set of interior point sources with at least five ordinary cusps at that order, counted by parameter. One may take $n=1$ if curvature vanishes at most once, and $n=2$ if it vanishes at least twice. In the everywhere positively curved case the argument gives at least six ordinary cusps at order one.

This would answer [Conjecture 2 of Bor, Spivakovsky and Tabachnikov](https://arxiv.org/pdf/2406.11074#page=3) as formulated in [PC-91511](https://github.com/OpenRSI-Foundation/physics-commons/issues/14684). The second part explicitly allows strict convexity in the sense of no boundary segment. It needs no finite-order condition on zeros of curvature. The ellipse results in the cited paper and in [Uskova](https://arxiv.org/pdf/2606.04132) concern the other direction.

## 1. A test on the space of lines

Orient the curve counterclockwise. Let $J$ rotate through a positive right angle, $s$ denote arclength, $N$ the outward unit normal, $T=JN$ the unit tangent, and $N_s=kT$ with $k\ge0$. Use the determinant $x\times y$ on vectors. A line with direction $v=(\cos\alpha,\sin\alpha)$ through $X$ has coordinate $z=X\times v$. For a one-parameter family the signed expression for inflection is
$$
 I=\dot\alpha\ddot z-\ddot\alpha\dot z+z\dot\alpha^3. \tag{1}
$$
Indeed the homogeneous line coordinates are $(\sin\alpha,-\cos\alpha,-z)$, whose determinant with their first two derivatives gives (1) up to a fixed sign. Changing origin adds a first harmonic to $z$ and leaves (1) unchanged. Under reparametrization it acquires the cube of the parameter derivative.

An interior pencil is immersed in line space. Reflecting at the next hit is a local diffeomorphism for transverse rays. Its inverse uses the previous hit and the same reflection law. All finite hits here are transverse by strict convexity. A simple zero of (1) gives an ordinary cusp of the envelope. Indeed take affine dual coordinates writing the dual curve as $(u,g(u))$ with $g(0)=g'(0)=0$. This uses a projective choice of chart and includes contacts at infinity. The determinant test gives $g''(0)=0$, $g'''(0)\ne0$. In matching primal coordinates the envelope is $(g',g-ug')$ up to signs, so has independent second and third derivatives at its stationary point. This gives the ordinary semicubical cusp by the smooth cusp criterion (normalize the first coordinate to a square and separate the even and odd parts of the second). Five distinct simple zeros persist on an open set by the implicit function theorem.

## 2. First reflection and a signed four-point test

Put the source $O$ at the origin. Write $X=pN+tT$, $p>0$, $r=|X|$ at the hit. Then
$$
 p_s=kt,\quad t_s=1-kp,\quad r_s=t/r,\quad \phi_s=p/r^2>0
$$
for the launch angle $\phi$. The reflected line passes through $Y=2pN$ with direction $V=(tT-pN)/r=JU$, $U=(tN+pT)/r$. Thus $Y_s=bU$, $U_s=\omega V$ where $b=2kr$, $\omega=2k-p/r^2$. Substitution of $z=Y\times V$ into (1), with parameter $s$, gives
$$
 I=\omega b_s-b\omega_s
 =-2(p/r)^4 f_s,\qquad f=k(r/p)^3. \tag{2}
$$
No division by $\omega$ is needed.

For $e=(\cos\phi,\sin\phi)=X/r$ differentiate $Z=N/p$. One gets $Z_\phi=fJe$. In particular $\int f e\,d\phi=0$ by closure. A constant $f$ would give $Z=d+fe$ and $1=d\cdot X+fr$. Since $f>|d|$ by positivity of $1/r$ in every direction, this would be an ellipse, including the circle. Hence $f_\phi$ is nonzero somewhere and orthogonal to $1,\cos\phi,\sin\phi$.

It follows that $f_\phi$ has four cyclically alternating strict sign witnesses. Otherwise its positive and negative sets, both nonempty, could be separated into two complementary arcs. A line through the two separating points on the unit circle gives an affine function of $e$ with matching signs, contradicting orthogonality. This argument permits intervals of vanishing derivative.

## 3. Producing an additional pair of sign changes

On a curved arc use the angle $\theta$ of $N$, primes for its derivatives and $R=1/k$. Introduce
$$
 A=R'/(3R),\quad a=t/p,\quad w=pR/r^2-1,\quad F=A-aw.
$$
At a fixed hit $(a,w)$ are coordinates on the source half-plane $p>0$ since $p=R/((1+w)(1+a^2))$, $t=ap$. At a fixed source,
$$
 a'=(1+a^2)w,\qquad w'=(1+w)(3A-a-2aw),\qquad
 F=-\tfrac13(\log f)' .
$$
At $F=0$ we have $w'=a(w^2-1)$. Thus the double-zero equations $F=F'=0$ are exactly
$$
 aw=A,\qquad w^2-a^2=A'-2A^2,\qquad
 (w+ia)^2=A'-2A^2+2iA=:D. \tag{3}
$$
The first two equations are summarized by the third. At $D\ne0$ the source Jacobian of $(F,F')$ is invertible. Indeed substitution of $aw=A$ in $F'$ changes its differential on the zero set only by a multiple of $dF$, and complex squaring there has invertible differential. Along a smooth branch $O(\theta)$ of (3), differentiation gives
$$
 \partial_O(F,F')\,O'=(0,-F'')^{\mathsf T}.
$$
We show that some interior point of a branch has $O'\ne0$.

Take a point where $k$ is maximal, $R=R_0$ minimal. The center $X-R_0 N$ is interior. In fact the disk of radius $R_0$ there is supported inside all tangent half-planes. For another normal at forward angle $\delta\le\pi$, the projection of the boundary displacement on that normal is the integral of $\sin(\delta-\theta)$ in arclength, with initial angle zero. This integral is at least $R_0(1-\cos\delta)$ since $R_0\,d\theta\le ds$. Use the backward arc for the other half. At this maximum $A=0$, $D=A'\ge0$. If $D>0$ take $a=0$, $w=\sqrt D$. The source lies between the disk center and the boundary, strictly inside. If $D=0$ the root is the disk center. Both roots at nearby nonzero values are then interior. If necessary first follow the zero interval of $D$ to its endpoint. Along it $R$ and the center are constant. It cannot reach a zero of $k$ or be the entire curve by nonellipticity. This yields an interior start with $D\ne0$ even for a nonisolated zero set.

If every interior branch were stationary, follow this one along the component of $k>0,\ D\ne0$ on the unwrapped angle axis. Its source would stay fixed by local constancy and continuation. More explicitly, on approaching any interior endpoint of continuation the fixed interior source still gives $w>-1$ and the same root in (3), so the continuation extends. Throughout this interval $f$ is a positive constant. At a boundary point with $k=0$ this is impossible by continuity for the fixed source. At an endpoint with $D=0$ we would have $(a,w)=(0,0)$. But along the branch
$$
 a'=(1+a^2)w,\qquad w'=a(w^2-1),
$$
so uniqueness at that endpoint would give the identically zero solution. The only remaining possibility is a full turn with $f$ constant, already excluded. This proves the assertion.

At the moving point $F''\ne0$ and $\partial_O F\ne0$. There is a genuine quadratic zero of $f_\phi$ with the same strict sign just to its two sides. Displace the source slightly to reverse the sign in the middle while preserving both flank signs. This adds two changes to the previous four. To see the count precisely, in the original cyclic list insert the two flank witnesses in a small arc about the zero avoiding all four old witnesses. Insertion cannot reduce the cyclic number of sign changes. The new middle witness adds two.

Finally we can avoid all other multiple zeros on $k>0$ by one more small source displacement preserving the strict signs. Indeed the bad sources lie in a countable union of smooth curve images from the two local roots of (3) where $D\ne0,\ w>-1$, and in the image of the smooth center map on curved arcs where $D=0$. This union has area zero. Of at least six disjoint sign-changing intervals at most one contains a zero of $k$ if curvature vanishes at most once. The other intervals yield distinct ordinary cusps by (2). This finishes the first case.

## 4. A second-reflection formula

Suppose there are at least two distinct flat points, meaning $k=0$. We will use three near-normal or oblique rays on one part of the pencil and two nearly tangent rays. We first derive a formula for the former.

At a hit let $u=\dot s$, let $\beta$ be the incoming angular velocity, $c=T\cdot v$ and $-h=T\times v$ for the incoming unit direction. Here $h>0$. In (1) put the origin at this particular hit and hold it fixed when differentiating. For signed sine $q$ of the direction from the tangent,
$$
 z=0,\quad\dot z=q u,\quad
 \ddot z=q\dot u+2c\beta u-kcu^2 .
$$
For the outgoing family $q$ changes sign, $\beta$ becomes $2ku-\beta$, and $\dot\beta$ becomes $2k_s u^2+2k\dot u-\dot\beta$. Subtracting gives
$$
 I_{\rm out}-I_{\rm in}=2u^2[-hk_s u+3kc(ku-\beta)]. \tag{4}
$$

Denote consecutive hits by $A,B$ (letters local to this part), chord length by $L$, and set $v=(B-A)/L$, $c_i=T_i\cdot v$, $h_A=T_A\times v>0$, $h_B=-T_B\times v>0$. Put $u=\dot s_A$, $b=\dot s_B$. Differentiating the chord gives its angular velocity $\gamma=(h_Au+h_B b)/L$. The incident angular velocity at $A$ is $2k_A u-\gamma$. Since a pencil has $I=0$, (4) twice, divided by $2 h_B b^3$ for $b\ne0$, gives the following polynomial in $\tau=u/b$.
$$
 \begin{aligned}
 G={}&-k_{s,B}+3k_B c_B(k_B/h_B-1/L)\\
 &-3k_B c_B h_A\tau/(L h_B)+3k_A c_A\tau^2/L\\
 &+\big[-h_A k_{s,A}+3k_Ac_A(h_A/L-k_A)\big]\tau^3/h_B . \tag{5}
 \end{aligned}
$$
Here $k_{s,B}$ means the arclength derivative at $B$, and likewise at $A$.

For an incoming segment of length $d$ the incident angular velocity is $h_Au/d$. Hence
$$
 \tau=\frac{h_B d}{(2k_A L-h_A)d-h_A L}. \tag{6}
$$
This coordinate extends through $d=0$ with nonzero derivative there for distinct hits. For fixed $B$, $O=A-d v_{\rm in}(A,B)$ has nonsingular differential in $(s_A,d)$ at $d=0$ because $v_{\rm in}$ is transverse. Specifically the Jacobian from $(s_A,d)$ to $O$ has nonzero determinant of absolute value $h_A$ at zero and $\partial_d\tau=-h_B/(h_A L)$. It follows that $(s_A,s_B,\tau)$ are smooth joint coordinates for $(O,s_B)$ near this boundary limit. On compact $B$-arcs away from a chosen limit point $S=A$, the implicit parametrizations glue for $O$ sufficiently close to $S$ by uniqueness near $d=0$. For interior $O$ they give $d>0$, and strict convexity gives the specified first and second hits. By (6) and the nonzero derivative of first hit with launch angle, $s_B$ is a regular local parameter for the rays. Thus a simple zero of $G$ at fixed interior $O$ gives an ordinary cusp.

## 5. Three inflections away from grazing

Take a component of $k>0$ with endpoints $P,Q$. They are different since there are at least two flat points. Select $S$ on the complementary open arc close to $P$ with $k_S>0$ so that, at $A=S$ and for each $B=P,Q$,
$$
 c_A\ne0,\qquad \partial_{s_A}(c_B/L)\ne0. \tag{7}
$$
We also take $S$ outside the image of the critical points of the map $B\mapsto B-N_B/k_B$ on $k_B>0$ (points with $k_{s,B}=0$).

Here are details of this choice. Arbitrarily close to $P$ on the specified side there are open intervals of positive curvature, by strict convexity. For $B=P$, the first condition holds by tangency of short chords and the second follows by differentiating $T_P\cdot(P-A)/|P-A|^2$, which has a simple pole in arclength. For $B=Q$, vanishing of $c_A$ on an interval forces an arc of a circle centered at $Q$. Constancy of $c_B/L$ there forces a line or a circle through $Q$ by its level equation. A line is excluded. For the circle centered at $Q$ the radius is bounded above. For the level circles, the radius $1/(2|c_B/L|)$ stays bounded if $c_B/L$ has nonzero limit at $P$. If the limit is zero, there is another exclusion. Its derivative there is nonzero because $T_Q\cdot(Q-P)=0$ then implies $T_Q\cdot T_P\ne0$ by transversality of the chord at $P$. Thus in this case no constant interval occurs close to $P$. Since $k_A$ tends to zero, both exclusions hold on dense open subsets of a sufficiently close interval. Finally the critical image above has zero length. This follows by covering the critical set on each compact curved subarc by intervals on which the center-map speed is arbitrarily small. This proves the choice.

At $\tau=0,A=S$, (5) is exactly $-h_B^3\,\partial_{s_B}(k_B/h_B^3)$ with $h_B$ computed on the chord from $S$. Indeed $\partial_{s_B}h_B=c_B(k_B-h_B/L)$. The smooth nonnegative function $k_B/h_B^3$ vanishes at $P,Q$, is positive on the arc between, and takes positive values arbitrarily close on the other sides too. The mean value theorem supplies four successive strict signs $+,-,+,-$ of $G$, the first and last just outside that arc. Keep the compact interval between the outer witnesses disjoint from $S$. Make each exterior piece short enough for (7) to hold throughout it. The four signs persist for all sufficiently close interior sources.

We justify that the intervening zeros can be made simple, even for infinitely flat minima. At the limiting curved points where $G=0$, if $c_B\ne0$ then $\partial_\tau G\ne0$. If $c_B=0$, then $k_{s,B}=0$ and $\partial_{s_A}c_B\ne0$ by transversality at $A$. Thus $\partial_{s_A}G\ne0$ unless $k_B=1/L$, in which case $S$ is the excluded critical center. At limiting flat points (7) holds. Suppose that $G$ had zeros with both these partials zero approaching such a point from $d>0$. From (5),
$$
 0=-3k_B c_B h_A/(Lh_B)+6k_A c_A\tau/L+O(\tau^2).
$$
Since $k_A c_A$ stays bounded away from zero, $0<|\tau|\le C k_B$. But
$$
 \partial_{s_A}G=-3 k_B\,\partial_{s_A}(c_B/L)
       +O(k_B^2+k_B|\tau|+\tau^2)
$$
cannot vanish. All denominators are bounded away from zero on these compact separated arcs. This contradiction and compactness prove regularity of the joint zero set for all nearby interior sources.

Project this smooth two-dimensional zero set in $(O,s_B)$ to the source plane. By Sard's theorem regular values have full measure there. At any such value each zero has nonzero derivative in $s_B$ at fixed $O$ (the projection would otherwise have a vertical kernel). We may use open arcs around the interval or restrict to the interior, since the endpoints have strict signs. There are at least three distinct ordinary cusps on this part of the family.

## 6. Two additional grazing directions

Approach $S$ along its inward normal with $O=(0,\epsilon^2/2)$, in local tangent and inward-normal coordinates scaled by a fixed similarity so $k_S=1$. In either tangent direction choose the horizontal coordinate toward that direction. In coordinates $x=\epsilon X$, $y=\epsilon^2 Y$ the mirror converges smoothly on compact sets to $Y=X^2/2$. Use initial slope $\epsilon a$ and positive horizontal velocity. In scaled coordinates the slope is $a$. Reflection of a slope $\epsilon m$ at tangent slope $\epsilon q$ gives scaled outgoing slope
$$
 \epsilon^{-1}\tan(2\arctan(\epsilon q)-\arctan(\epsilon m))
 \longrightarrow 2q-m
$$
smoothly. Write $d_0=\sqrt{1+a^2}$. The limiting first and second abscissas are $a+d_0,\ a+3d_0$ by intersecting the parabola, first with the pencil, then with the reflected slope $a+2d_0$. Both intersections are transverse and forward, uniformly near $a=0$. Hence these local calculations describe the actual first two hits for small $\epsilon>0$, with smooth convergence through every needed derivative.

For the final line $Y=mX+c$ the limiting pair is
$$
 m=a+4d_0,\qquad c=(a+3d_0)^2/2-m(a+3d_0).
$$
The determinant in this affine dual chart is
$$
 m' c''-m'' c'=-12t(1+4t+5t^2),\qquad t=a/d_0
$$
(primes now in $a$). Its zero at zero is simple. For each fixed positive $\epsilon$ the scaling is projective, so the resulting ordinary cusp survives in the original coordinates. At each end the ray is parametrized regularly by $a$ because its initial angle has derivative of absolute value $\epsilon/(1+\epsilon^2 a^2)$. This gives one per tangent direction, with second hit near $S$, separate from Section 5.

Take $\epsilon$ sufficiently small and then perturb the interior source within the open set retaining both grazing zeros and the four strict signs. Choose a regular value as in Section 5. All five simple zeros now persist together on a nonempty open set at the single order two. This proves the claim without interpreting a degenerate sign change as a cusp. $\square$
