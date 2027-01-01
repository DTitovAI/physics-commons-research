# Finiteness of the fundamental group in the locally hyperkähler case

**Theorem (proposed answer to PC-13012).** Let $M$ be a smooth connected complete noncompact oriented Ricci-flat four-manifold, with $W^+=0$ and $|\mathrm{Rm}|=O(d(o,\cdot)^{-2})$ at infinity. If $\pi_1 M$ is infinite, $M$ is flat. Thus the answer under the nonflatness requirement is **no**.

This is the question in Li and Sun, [Question 4.6](https://arxiv.org/abs/2410.11168) and [Question 5](https://arxiv.org/abs/2606.10443). One external geometric input is important. I use Li and Zhang, [On the structure and asymptotic geometry of gravitational instantons, I, v2](https://arxiv.org/abs/2612.10407v2), §1.1, (1.1) and Corollary 1.3, to get finite generation. All the analysis below also works with finite generation supplied directly. No assertion about curvature decay measured from a single point of the universal cover is used.

## 1. Two volumes

Write $X\to M$ for the universal Riemannian covering, choose a lift $z$ of $o$, and put $U(R)=|B_X(z,R)|$, $V(R)=|B_M(o,R)|$. Below, $c,C$ are strictly positive constants independent of the large radius $R$ and may change. Assume both nonflatness and an infinite deck group.

The decay in (1.1) of Li and Zhang follows by enlarging the constant on a compact ball. Their Corollary 1.3 gives the interior of a compact smooth manifold with boundary, hence a finitely generated group by the collar theorem and compact triangulation. For a finite symmetric generating set choose $A\ge1$ bounding all generator displacements at $z$. A word ball of radius $m$ contains at least $m+1$ elements, by taking prefixes of a shortest word of length at least $m$. This avoids any torsion assumption. Above the complement of the cut locus in $B_M(o,R)$, lift the unique minimizing radial paths from each of these distinct images of $z$, taking $m=\lfloor R\rfloor$. These sheets are disjoint by reverse lifting, each has volume $V(R)$ and all lie within $(A+1)R$ of $z$. Bishop–Gromov comparison gives
$$
 U(R)\ge cR V(R) \qquad (R\ge 2).                                      \tag{1}
$$

## 2. A scalar potential on the base made from heat on the cover

Use $\Delta=\mathrm{div}\nabla$, with scalar heat kernel $p_Y(t,x,y)$ for $e^{t\Delta}$ on $Y$. I use the classical Li–Yau two-sided Gaussian bounds on complete manifolds of nonnegative Ricci curvature, in the form
$$
 \frac{c\,e^{-C d(x,y)^2/t}}{|B_Y(x,\sqrt t)|}\le p_Y(t,x,y)
 \le\frac{C\,e^{-c d(x,y)^2/t}}{|B_Y(x,\sqrt t)|}.
$$
The one-center form follows from the two-center form by volume doubling. I also use the Cheeger–Yau comparison $p_Y(t,x,x)\ge(4\pi t)^{-2}$ in dimension four. These apply to both $Y=X,M$. For the latter comparison one can argue directly. The Euclidean radial Gaussian based at $y$ is a weak subsolution by the distributional Laplacian comparison $\Delta d_y\le 3/d_y$ and its decreasing radial profile. Start at time $\epsilon>0$ on a smooth bounded domain containing $B(y,L)$ and subtract the supremum of the Gaussian at distances at least $L$ for times up to a fixed final time. Compare with the Dirichlet evolution from the unsubtracted initial Gaussian, let $\epsilon$ decrease to zero (the initial measures converge to $\delta_y$), then exhaust as $L$ tends to infinity. The subtracted constant tends to zero. With $g$ the radial Gaussian, $M_{L,T_0}$ this constant and $v$ the nonnegative Dirichlet solution, $(g-M_{L,T_0}-v)_+$ vanishes outside $B(y,L)$. The initial Gaussian has its Euclidean unit-mass limit in normal coordinates. Outside any fixed smaller ball the Gaussian tail tends to zero by the Bishop–Gromov Euclidean volume upper bound, summing over dyadic annuli.

The bundle of self-dual forms is flat (the curvature block is zero by $W^+=0$ and Ricci-flatness), hence has a parallel orthonormal frame on $X$. Use the real operator
$$
 D:\Omega^0\oplus\Omega^+\to\Omega^1,\qquad D(f,\beta)=df+\sqrt2\,d^*\beta .
$$
Then $DD^*=dd^*+2d^*P_+d$ is the Hodge Laplacian, equal to the connection Laplacian on one-forms. Here $P_+=(1+*)/2$ and $d^*\circ\star\circ d=0$ on one-forms, with $\star$ the Hodge star. Also $D^*D$ is four copies of $-\Delta$ in the parallel frame. Indeed the cross terms vanish, $2P_+dd^*\beta=dd^*\beta+d^*d\beta$ for self-dual $\beta$, and the Hodge curvature term on parallel forms vanishes. These identities apply to the self-adjoint heat operators. For example the block operator with off-diagonal entries $D,D^*$ is Dirac type on a complete manifold, hence essentially self-adjoint, as are the connection Laplacians. Equivalently use the usual completeness cutoffs with gradient $O(1/R)$ in the deficiency equations.

For $y$ any lift of $x$ define functions on $M$ by
$$
 q_t(x)=p_X(t,y,y),\qquad \sigma_t(x)=4q_t(x)-\mathrm{tr}\,K_1(t,y,y),
$$
where $K_1$ is the kernel of $e^{-tDD^*}$. Invariance follows from naturality under deck isometries. We have
$$
 0\le\sigma_t\le 4q_t,\qquad \partial_t\sigma_t=2\Delta_M q_t.              \tag{2}
$$
In fact diagonal positivity follows from the heat semigroup at two half times, and the operator norm of the one-form kernel is bounded by the scalar kernel by heat domination (apply the scalar maximum principle to the regularized norm of a connection heat solution on Dirichlet exhaustions). The exhaustion limits for both semigroups follow by form convergence on the increasing Dirichlet domains, with compactly supported smooth sections as form core. Interior parabolic regularity at positive times gives the kernel inequality, equivalently test against localized smooth sections before taking pointwise limits.

For the differential identity, $DD^*e^{-tDD^*}=D e^{-tD^*D}D^*$ by functional calculus. Differentiate the scalar kernel in **both** variables. In orthonormal frames at the common point write $D=\sum_i A_i\nabla_i$. The coefficients are parallel as a bundle map and $\mathrm{tr}(A_i A_j^*)=4\delta_{ij}$ by polarization of the principal symbol of $D^*D$, using reality of the matrices so the two mixed traces coincide. Acting on the right by the adjoint differentiates the second kernel variable with a plus sign by integration by parts. Thus
$$
 -\partial_t\mathrm{tr}\,K_1(t,y,y)
   =4\sum_i\nabla_i^{(1)}\nabla_i^{(2)}p_X(t,y,y).
$$
The Laplacian of the diagonal restriction is twice $\partial_t q_t$ plus twice the same mixed derivative sum. This proves (2).

The local heat expansion gives, smoothly on compact subsets,
$$
 q_t=(4\pi t)^{-2}+O(1),\qquad
 \sigma_t\longrightarrow \rho=\frac{\sum_{i,j,k,l} R_{ijkl}^2}{12(4\pi)^2}.
$$
Indeed, scalar curvature and both endomorphism terms vanish. The purely metric terms cancel in the difference of equal ranks. The bundle term at order four is $\mathrm{tr}\,\Omega_{ij}\Omega_{ij}/12$ inside the common factor, see [Vassilevich, (4.28)](https://arxiv.org/abs/hep-th/0306138). For the cotangent connection the trace is minus the full curvature square, and we subtract that contribution. Only the local expansion is used here. It follows by the interior heat parametrix, equivalently by localizing to a relatively compact neighborhood and using finite propagation for the associated wave kernel in the Gaussian representation of heat. There is no assertion of a uniform remainder at infinity.

Consequently
$$
 H_T=\int_0^T(q_t-(4\pi t)^{-2})\,dt\ge0,\qquad
 2\Delta_M H_T=\sigma_T-\rho.                                           \tag{3}
$$
Since the metric was assumed nonflat, the continuous nonnegative curvature density $\rho$ is positive at some point and has positive integral on a fixed compact ball.

## 3. An estimate at a possibly collapsed point

We first prove a local volume fact in dimension four. Suppose $Y$ is complete with globally nonnegative Ricci curvature for Bishop–Gromov, and $|\sec|\le K/R^2$ on $B_Y(y,R/2)$. Put $w(s)=|B_Y(y,s)|$. With constants depending only on $K$,
$$
 \mathrm{inj}_Y(y)\ge c\,w(R)/R^3,\qquad
 w(s)\ge c\min\{s^4,s^3w(R)/R^3\}\quad(0<s\le R).                       \tag{4}
$$

Here are details of the multiplicity issue in (4). Scale $R$ to one. Take $L<1/4$ so small in terms of $K$ that the exponential map $F=\exp_y$ on the tangent ball of radius $L$ is nonsingular, by Jacobi comparison, for instance taking $L\sqrt{1+K}<1/10$. Endow this ball with the pullback metric. Its radial distance from zero is Euclidean radius by Gauss' lemma, and the metric is uniformly comparable to Euclidean by Rauch comparison. Short paths from a given preimage lift uniquely as long as their length plus the starting radius is less than $L$, by continuation in a compact subball.

We detail the convexity used below. On the chart the Hessian of half the squared radius is at least half the metric by radial Hessian comparison, taking $L$ smaller if necessary. For a concentric ball of radius $b\le L/2$ and an interior point $u$, consider the open star domain of velocities at $u$ whose geodesic on $[0,1]$ stays in that ball. Such velocities have length at most $3b$, by the midpoint bound from this Hessian inequality. The endpoint map is nonsingular by curvature comparison and is proper into the ball. Indeed along a sequence with endpoints in a compact subset, the entire arcs stay in a compact subball by convexity of squared radius and have bounded speed. Its image is open and closed. Being a connected covering of a simply connected ball, it is one-to-one. In particular for points in $B(0,L/10)$ the unique joining arc in $B(0,L/2)$ minimizes in the chart, since going out to radius $L/2$ is longer than going via zero. Half the squared distance from any such point has positive definite Hessian on $B(0,L/10)$ by the same Hessian comparison along these arcs.

Write $n(s)=\#(F^{-1}(y)\cap B(0,s))$, finite for $s<L$. At a preimage $u$ of $y$ of radius at most $L/8$ there is a local isometry $\tau_u$ on $B(0,L/4)$ into the chart, sending zero to $u$ and satisfying $F\tau_u=F$. Lift the projected radial geodesics starting at $u$. Smoothness follows from geodesic dependence and the differential of $F$ at $u$. This map is injective there by uniqueness of geodesics from $u$ in the radius $L/2$ ball (the lifted arcs stay within radius $3L/8$). Volume counting gives
$$
 n(2s)\,w(s)\ge c s^4,\qquad n(L/8)\,w(L/4)\le C L^4
 \qquad (s<L/16).
$$
For the first inequality lift the same path of length less than $s$ back to $y$ from all preimages in the radius $s$ ball of a given point, and integrate multiplicities. For the second lift one minimizing path outward to each point of $B_Y(y,L/4)$ from every preimage counted in $n(L/8)$, then integrate. Distinct starts give distinct endpoints.

Take $\delta=L/1000$ and $s<\delta/100$. If $F$ is injective on $B(0,s)$ we have $w(s)\ge cs^4$ and $w(1)\le\omega_4$. Otherwise the first path argument supplies a nonzero return $u$ of radius less than $2s$. Iterate $\tau_u$ from zero until the orbit leaves $B(0,\delta)$. Each step has length at most $2s$ by local isometry applied to the preceding joining arc. More explicitly the first step has length $|u|$ and each next step is bounded by the length of the preceding minimizing arc, which stays in the domain by convexity. The orbit must exit. Otherwise finiteness of the fiber and injectivity give a periodic orbit. The sum of squared distances to that orbit has a unique minimum on $B(0,L/10)$, attained inside $B(0,3\delta)$ by comparison with the value at zero and strict convexity. The image of this minimum under $\tau_u$ has radius less than $4\delta$ and the same sum, since the short joining arcs map to the unique joining arcs and the orbit is permuted. This gives a fixed point. A lift of $F$ through the local diffeomorphism $F$ agreeing with the identity at a point agrees everywhere on the connected domain, contradicting $u\ne0$.

Using first crossings of radii spaced $8s$ apart on this orbit yields at least $c/s$ returns with mutual distances greater than $4s$, all within $2\delta$. At each, transplant all $n(2s)$ returns by its radial lift $\tau$. The translated radial paths start at radius at most $2\delta$ and have length at most $2s$, so they stay inside $B(0,4\delta)\subset B(0,L/2)$ by the radial distance bound. These groups are disjoint inside $B(0,L/8)$. Thus $n(L/8)\ge(c/s)n(2s)$, which gives $w(s)\ge cs^3 w(1)$ by doubling. It also gives $s\ge c w(1)$ whenever injectivity fails, since $n(2s)\ge1$. For $s\ge\delta/100$ use Bishop–Gromov directly. This proves both parts of (4) after restoring scale.

For Ricci-flat $Y$ we now show
$$
 \int_0^{R^2}\!\!\left[p_Y(t,y,y)-(4\pi t)^{-2}\right]dt
 \le C R^6/w(R)^2 .                                                     \tag{5}
$$
Set $a=c_0 w(R)/R^3$, using $w(R)\le\omega_4 R^4$ and choosing $0<c_0\le1$ so small that $4a<\mathrm{inj}_Y(y)$, $4a<R/2$ and curvature in units $a$ is small on $B(y,4a)$. From $a^2$ to $R^2$ the integrand is at most $C/(a t^{3/2})$ by (4) and Li–Yau, giving $C/a^2$.

For earlier times rescale $a$ to one. In the radius two normal ball let $r=d(y,\cdot)$, $S$ the radial shape operator on the perpendicular space. Hessian comparison gives $S-I/r=O(r)$. The trace Riccati equation and zero Ricci curvature give
$$
 (r^2(3/r-\Delta r))'=r^2|S-I/r|^2,\qquad 0\le 3/r-\Delta r\le Cr^3 .
$$
Multiply the Euclidean Gaussian $g_t=(4\pi t)^{-2}\exp(-r^2/(4t))$ by a fixed smooth radial cutoff equal to one for $r\le1$ and supported in $r<2$. It has initial mass $\delta_y$. The absolute heat residual is bounded by $C(r^4/t)g_t$ plus an exponentially small annular term, by the radial Laplacian formula. Its $L^1$ norm is at most $Ct$ and its sup norm at most $C/t$ for $0<t\le1$. In Duhamel's integral at $y$, for residual times $s<t/2$ use $p_Y(t-s,y,\cdot)\le Ct^{-2}$ by local noncollapse. For $s\ge t/2$ use heat mass at most one. The two bounds give $C$ for the absolute diagonal error uniformly up to time one. This representation follows also by differentiating the convolution from $s=\epsilon$ and taking $\epsilon\downarrow0$. Rescaling contributes $a^{-4}a^2$, proving (5).

## 4. Incompatible bounds for the potential

Choose $T=R^2$. Write $P_s$ for scalar heat flow on **$M$**. Equation (3) yields
$$
 2 H_T(x)\ \ge\ \int_0^T P_s(\rho-\sigma_T)(x)\,ds.                    \tag{6}
$$
Indeed on any smooth relatively compact exhaustion domain solve the inhomogeneous heat equation with source $\rho-\sigma_T$ and zero parabolic boundary data, and dominate by the stationary nonnegative $2H_T$. Pass to the limit separately in both source terms by monotone convergence. The following bound gives integrability. For $v\in M$, lift along a minimizing path from $o$ to apply Bishop–Gromov on $X$ with center the endpoint. Then
$$
 \sigma_T(v)\le C(1+d(o,v)/R)^4/U(R).
$$
For $d(o,x)\le R$ and $0<s\le T$, Li–Yau and doubling on $M$ bound the heat average of the fourth power here by a constant (sum over dyadic annuli of radii $2^j\sqrt s$ about $x$). On the other hand, for $T/2\le s\le T$ the kernel from any such $x$ to the fixed positive-mass ball of $\rho$ is bounded below by $c/V(R)$ for large $R$. Hence
$$
 H_{R^2}(x)\ge c R^2/V(R)-C R^2/U(R)\ge c' R^2/V(R)                    \tag{7}
$$
by (1). At $o$, using the same compact ball at each time $s\ge1$ gives the stronger inequality
$$
 H_{R^2}(o)\ge c J(R)-C R^2/U(R),\qquad J(R)=\int_1^R r/V(r)\,dr.        \tag{8}
$$

Take $x$ at distance $R$ on a ray and the corresponding lift $y$ reached by that ray. All of $B_X(y,R/2)$ projects into the region at base distance at least $R/2$, so (5) applies with uniform $K$. By doubling $|B_X(y,R)|\ge U(R)/16$. Thus (7) implies
$$
 cR^2/V(R)\le C R^6/U(R)^2,\qquad
 U(R)^2\le C R^4 V(R),\qquad V(R)\le C R^2
$$
using (1) once more. In particular $J(R)\to\infty$. But at the **fixed** point $o$ the integral up to time one is finite and the rest by Li–Yau is bounded above as follows,
$$
 H_{R^2}(o)\le C+C\int_1^R r/U(r)\,dr=o(J(R)).
$$
Indeed $V(r)/U(r)\to0$, so splitting at any sufficiently large fixed radius proves the little-oh assertion. Also $R^2/U(R)\le C J(R)/R$ by (1) and integrating over $[R/2,R]$ in $J$. This contradicts (8) and proves the theorem.

## 5. Scope and checks

The argument distinguishes the two heat spaces throughout. Replacing the cover by the base in the diagonal heat kernel would lose (1) in the last step. The nonnegative local density in (3) disappears on a flat quotient, exactly where examples with infinite fundamental group exist. No volume growth exponent, free abelian subgroup, uniform injectivity radius, or global parallel triple on the quotient was assumed. The conclusion does not classify the finite deck groups. The proof uses the cited finite-type theorem from a preprint as a mathematical input. The supplied finite checks concern identities only.

For the Gaussian estimates see P. Li and S.-T. Yau, [On the parabolic kernel of the Schrödinger operator](https://doi.org/10.1007/BF02399203), §§3–4, in particular Theorem 4.1 for the lower bound. The diagonal comparison argument is included above. The standard comparison, completeness and local parametrix theorems are used as background results without rederiving them. In the local coefficient formula repeated curvature indices run over ordered pairs. All kernels are with respect to Riemannian volume.
