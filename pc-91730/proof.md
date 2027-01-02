# A finite initial Steklov spectrum detects isosceles triangles

## 1. Claim and inputs

**Theorem.** There is an integer $N$ such that if two Euclidean triangles of perimeter one have the same first $N$ positive Steklov eigenvalues with multiplicity, and one is isosceles, then so is the other. Moreover, in a sufficiently small neighborhood of degeneration it suffices to use the first two positive eigenvalues for this test.

This answers the existence question in [PC-91730](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91730), [proposal 17982](https://github.com/OpenRSI-Foundation/physics-commons/issues/17982). The argument gives no numerical global cutoff. We use the full-spectrum triangle rigidity theorem of [A. Uyar, v2, first theorem](https://github.com/aliuyar1234/steklov-rigidity-euclidean-triangles-lean4/blob/v2.0.0/PAPER.tex), [record](https://doi.org/10.5281/zenodo.25440414), as an input exactly for the nondegenerate interior. This is the preprint cited by the question. We have not independently certified its proof. For the earlier inverse problem see [Dryden et al.](https://arxiv.org/abs/2604.18977).

We build on [Xiao Huang, submission 19537](https://github.com/OpenRSI-Foundation/physics-commons/issues/19537), [pinned proof, especially §2](https://github.com/xiaohuang-6/pc-91730-steklov-triangle-n2/blob/f09d8553cd80eb404d4425bca9e8dc109307434b/proof.md). We use the limiting two-frequency ratio and its strict monotonicity. The common-split endpoints need more than convergence of individual eigenvalues. For one we control a second derivative along a contour. For the sharp end we compute a signed difference of order three, including a nonnegative correction from the other modes.

Multiplying all lengths by $c$ divides the eigenvalues by $c$. Thus we may use any common perimeter, and on a shape with varying perimeter $P$ we use $P\sigma_1$ and $\sigma_2/\sigma_1$ as the two observables.

## 2. The compact interior

Suppose a sequence of isosceles–scalene pairs agrees through indices tending to infinity, with both limits nondegenerate. Work in local analytic charts of labeled shapes, for example two side lengths with the third set by perimeter. Affine pullback to fixed triangles gives analytic Dirichlet and boundary forms $a,b$. In the $H^1$ norm given equivalently by $h=a+b$, the operator $h^{-1}b$ is compact, self-adjoint and nonnegative with positive eigenvalues $(1+\sigma_j)^{-1}$. Here and below a form also denotes its map to the dual. Compactness follows by compact trace. All finite eigenvalue lists are continuous, so the limiting spectra agree.

At each distinct positive eigenvalue of the limiting compact operator take a small isolating circle. The difference of the two characteristic polynomials on the corresponding spectral subspaces has real analytic coefficient germs on the product chart. Indeed the resolvent integral gives analytic projections and projecting a fixed basis gives local frames. The radii of the neighborhoods may depend on the circle. Form the ideal of all coefficient differences as germs. The real convergent power series ring is Noetherian, so finitely many of these differences generate it. Recall the short argument using Weierstrass division. For a nonzero ideal choose an element regular in the last variable by a linear change. Modulo that element the ring is finite over the ring in one fewer variables. Induction there makes the image ideal finitely generated as a module, which suffices on lifting.

All our pairs sufficiently far along satisfy these finitely many equations, since each selected cluster is covered in full. Pass to a subsequence fixing which sides on the first triangle coincide. Add that equality and the strict inequalities of scaleneness on the second triangle (squares of side differences positive). By [real analytic curve selection, §7](https://www.numdam.org/article/PSMIR_1986___4_29_0.pdf), there is a real analytic arc from the limiting pair in this semianalytic set for small positive times. Every cluster equation now vanishes **as a germ along the arc**.

We spell out why this suffices for simultaneous equality. On a common short compact arc interval each individual finite Steklov branch continues analytically. Locally reduce an isolated cluster to a real symmetric analytic matrix using an analytic $h$-orthonormal frame. In one parameter, subtract the scalar part and factor out the first nonzero Taylor power when the matrix is scalar at a crossing. The leading nonscalar matrix splits into smaller isolated clusters, so induction gives analytic branches and orthonormal vectors (the identically scalar case is immediate). There is no escape to infinite frequency in finite arc time. Differentiating $a(u,u)=\sigma b(u,u)$ along a normalized eigenvector cancels the eigenvector derivatives. The affine pullbacks give $|a'(u,u)|\le C a(u,u)$ and $|b'(u,u)|\le C b(u,u)$ uniformly there. Thus $|\sigma'|\le C'\sigma$. A finite endpoint limit therefore lies in another such finite cluster, which continues the branch. The same continuation works backwards. At crossings the multiset of analytic germs is unique by the identity theorem, including identical branches counted with their multiplicities.

Pair the branches as germs at zero by the cluster equalities. Analytic continuation keeps each pair identical throughout the same arc interval, and backwards continuation accounts for every finite eigenvalue at each time. This avoids assuming a common radius for the original cluster germs. Uyar's theorem contradicts scaleneness. In particular arbitrarily long coincidences cannot accumulate in the interior.

## 3. Degeneration and the broad isosceles end

Normalize the longest side to $[0,1]$ with third vertex $(\tau,d)$, $0<\tau\le1/2$, $d>0$, using reflection. Degeneration means $d\to0$. For $\tau$ bounded away from zero we record the limit in this normalization. Use the fixed reference triangle with base $[0,1]$ and vertex $(1/2,1)$. Map the horizontal coordinate piecewise linearly with slopes $p=2\tau,2(1-\tau)$ on the two halves and scale the vertical coordinate by $d$. The Dirichlet form divided by $d$ is
$$
 a_{d,\tau}(u)=\int (p^{-1} u_X^2+p d^{-2} u_Y^2).
$$
Boundary mass has weights $p$ on the base and $\sqrt{p^2+4d^2}$ on the sloping sides in horizontal reference measure. The limits of $\sigma_j/d$ are the eigenvalues of
$$
 \int_0^1 H_\tau(x) f'(x)^2\,dx,\quad
 2\int_0^1 f(x)^2\,dx,\qquad
 H_\tau(x)=\min\{x/\tau,(1-x)/(1-\tau)\}. \tag{1}
$$
Indeed bounded energy plus boundary mass controls the reference $H^1$ norm. The vertical derivative goes to zero. Compact boundary trace, weak lower semicontinuity on finite-dimensional spans of converging eigenfunctions, and testing with the limit subspace of vertically constant functions give both min-max bounds. This works along every sequence $\tau\to\tau_0>0$. The one-dimensional form domain is the vertically constant reference $H^1$ space, equivalently finite weighted energy and finite mass.

In the notation of Huang §2 the positive limits in this **unit-base** normalization are $\omega_j(\tau)^2/8$ with simple positive roots of
$$
 J_0(\omega\tau)J_1(\omega(1-\tau))
 +J_1(\omega\tau)J_0(\omega(1-\tau))=0.
$$
Indeed the finite-energy solutions on the two pieces are multiples of $J_0(\omega\sqrt{\tau x})$ and $J_0(\omega\sqrt{(1-\tau)(1-x)})$, with continuity of value and flux at the join. In fact on the left $(x f')'=-(\omega^2\tau/4)f$, so $-(H_\tau f')'=2(\omega^2/8)f$. The singular logarithmic solutions have infinite energy. Huang's unit-perimeter coefficient for eigenvalue divided by physical altitude is four times as large since the base then tends to $1/2$. Both give the same ratio. The ratio
$R_0(\tau)=\omega_2^2/\omega_1^2$ decreases strictly from $(j_{1,2}/j_{1,1})^2$ at $0$ to $(j_{1,1}/j_{0,1})^2$ at $1/2$, and $R_0''(1/2)=16R_0(1/2)$. Here $j_{\nu,j}$ denotes the $j$-th positive zero of $J_\nu$.

For clarity the latter facts follow by Huang's root argument. With $x_j=\tau\omega_j$, implicit differentiation at a root gives
$$
 \omega_j'/\omega_j=\frac{\phi(x_j)}{1-\tau},\qquad
 \phi(x)=\frac{J_0(x)J_1(x)}{x(J_0(x)^2+J_1(x)^2)}.
$$
At $1/2$ the first two $x_j$ are $j_{0,1},j_{1,1}$ respectively. At each such barrier $x_j'=\omega_j>0$, so each stays below its barrier to the left. Before $j_{0,1}$, $u=J_1/J_0$ solves $u'=1-u/x+u^2$, giving $u>x/2$ by expansion at zero and first contact. Hence $\phi'=(1-u^4-2u/x)/(x(1+u^2)^2)<0$ there. Beyond $j_{0,1}$ and below $j_{1,1}$, $\phi<0$. This proves strict decrease. Differentiating at $1/2$ gives the stated curvature. At zero split the root equation limits to $J_1(\omega)=0$ with simple positive roots and no extra roots near zero, by the series.

We need the curvature for actual triangles at **equal first frequency**. Write
$$
 F(d,\tau)=P(d,\tau)\sigma_1/d,\qquad R(d,\tau)=\sigma_2/\sigma_1.
$$
As $d\to0$, $F$ has a positive limit and $R$ tends to $R_0$. The convergence also holds for derivatives through order two with respect to $\tau$ and relative thickness $z$ on replacing $d$ by $dz$ near $z=1$. The limits are independent of $z$. To justify this, complexify $\tau,z$ near $1/2,1$. In the norm of $a_{d,1/2}+b_{d,1/2}$ at real base parameters, the form differences have operator norm at most $C(|z-1|+|\tau-1/2|)$ by the displayed coefficients, uniformly in small $d$. The isolated simple eigenvalues of $(a+b)^{-1}b$ corresponding to the first two positive modes have uniform gaps by convergence, including the next mode. Inverting by Neumann series and using the same isolating circles gives bounded holomorphic branches on fixed disks. Normal families, uniqueness on a real open set and Cauchy estimates give the asserted derivative convergence. Reflection permits $\tau$ on both sides of $1/2$.

In particular $\partial_d(d F)>c>0$. At fixed small $P\sigma_1$ solve for $d$ as a function of $\tau$ near $1/2$. The first and second derivatives of this $d$ are $O(d)$ by implicit differentiation in the relative coordinate $z$. Therefore the second derivative of $R$ along the contour is positive by the derivative convergence. The contour ratio is even about $1/2$, hence strictly larger off center. This rules out agreement with a broad isosceles triangle when both splits tend to $1/2$.

## 4. Sharp end and limiting modes

When $d,\tau\to0$, two long sides tend to equal length and the third shrinks. Use the long sides as a wedge with vertex at zero and bisector the positive horizontal axis. Choose perimeter two. Write
$$
 |y|<wx/2,\qquad x<a+k y,\qquad
 l=\sqrt{1+k^2},\quad r=w l,\quad
 c=(\sqrt{1+w^2/4}+w l/2)^{-1},\quad
 a=c(1-k^2w^2/4). \tag{2}
$$
Here $w\to0$, and the short side has length $c r$, so $r\to0$, even when $|k|\to\infty$. Indeed the two ends of the short side have $x=c(1\pm kw/2)$, tending to one. The sharp isosceles case is $k=0$. We must allow $k$ arbitrarily close to zero as well.

Use the forms and scaled eigenvalues
$$
 A(u,v)=w^{-1}\int_T\nabla u\cdot\nabla v,\quad
 B(u,v)=\int_{\partial T}uv,\quad H=A+B,\qquad \nu_j(w,k)=\sigma_j/w .
$$
Write $A(u)=A(u,u)$ and similarly for other forms. Map the fixed reference triangle $\Omega=\{0<X<1,\ |Z|<X/2\}$ onto (2) by
$$
 x=c(X+kw Z),\qquad y=c(wZ+kw^2 X/4).
$$
The physical gradient pulled back to $\Omega$ is denoted by $(g_x,g_y)$. Then
$$
 A=c^2(1-k^2w^2/4)\int_\Omega(g_x^2+g_y^2),\quad
 u_X=c(g_x+kw^2 g_y/4),\quad u_Z=cw(k g_x+g_y).
$$
For $H$-bounded families, $u_X$ is bounded and $u_Z=O(r)$ in $L^2$. Boundary mass on the two sides has weights $c(1\pm kw/2)\sqrt{1+w^2/4}$ in $dX$ and on the cut weight $cr$ in $dZ$. Thus $H$ controls the reference $H^1$ norm uniformly. Compact trace and the preceding gradient identities give the limiting forms
$$
 \int_0^1 X f'^2,\qquad 2\int_0^1 f^2.
$$
For the upper min-max bound use smooth functions of the **physical** coordinate $x$, which have $g_y=0$. The limiting eigenfunctions below are smooth, and the lower bound follows by compactness as in §3. This also explains why an arbitrarily large end slope does not affect the limit.

The positive simple limits are
$$
 \mu_j=j_{1,j}^2/8,\qquad
 f_j(x)=\frac{J_0(j_{1,j}\sqrt{x})}{J_0(j_{1,j})}.
$$
They satisfy $(x f_j')'=-2\mu_j f_j$, $f_j(1)=1$, $f_j'(1)=0$ and $\int_0^1 f_j^2=1$ by the Bessel integral (differentiate $s^2(J_0(s)^2+J_1(s)^2)/2$). For each fixed mode, including the constant, $H$-normalized eigenfunctions have gradients converging strongly after a sign choice in the pulled-back physical components. Indeed compact trace fixes the limiting boundary norm $1/(1+\mu_j)$ and weak limits solve the limiting equation by testing against smooth physical functions of $x$. Their limiting energy is exactly $\mu_j/(1+\mu_j)$, which exhausts the norm. In particular $g_y\to0$ and the gradient energy in $1-r<X<1$ tends to zero. For the weak limit equation this testing is legitimate even at the apex. On each interior interval it gives the Bessel ODE, finite weighted energy excludes the logarithmic branch at zero, and varying the test value at one gives the Neumann condition there. All such statements apply along every sequence with $r\to0$.

## 5. A common boundary residual

For $j=1,2$ use the trial function
$$
 U=U_j(x,y)=\operatorname{Re} f_j(x+iy).
$$
The series in the complex argument is entire. In this section write $\mu=\mu_j$. Near the short side set $s=(1-x)/w,\ z=y/w$, and $Q=z^2-s^2$. On $|1-x|+|y|\le C r$,
$$
 U=1+\mu w^2 Q+O(r^3),\qquad
 \nabla U=2\mu w(s,z)+O(r^2).
$$
Define $R_j(v)=A(U_j,v)-\mu_j B(U_j,v)$. We claim, uniformly for $r\to0$,
$$
 R_j=\mu_j L+O_{H^*}(r^2),\qquad
 L(v)=-4wk\int_{z_-}^{z_+} z\,v(a+kwz,wz)\,dz,\qquad
 z_\pm=c(\pm1/2+kw/4). \tag{3}
$$
Indeed $U$ is harmonic. On the long sides $w^{-1}\partial_n U-\mu U=O(w^2)$ by Taylor expansion at $y=0$ and the limiting ODE. On the cut $s=(1-a)/w-kz$ with $(1-a)/w=l/2+O(w)$ since $a=\sqrt{1+w^2/4}-wl/2$. Using $n=(1,-k)/l$ and the end expansion gives
$$
 w^{-1}\partial_n U-\mu U=-4\mu k z/l+O(r).
$$
For uniformity of this remainder when $l$ is large, the $x$ derivative error $O(r^2)$ is divided by $w l$. The $y$ derivative error is $O(wr)$ by evenness in $y$, before multiplication by $k/(w l)$. Integrate against the cut element $wl\,dz$. The reference trace controls the unweighted cut norm. This proves (3).

In fact
$$
 \|L\|_{H^*}\le C r^{3/2},\qquad
 L(e)=o(r^{3/2}) \tag{4}
$$
for each fixed $H$-normalized eigenmode $e$. To see this, straighten the last strip by coordinates $(X,Z/X)$ on $1-r<X<1$. The longitudinal derivative has norm at most $C$ times the physical gradient norm on that strip, and the transverse derivative has the extra factor $r$. Rescale the longitudinal interval to unit length and subtract the rectangle average. Poincaré and the trace inequality on the unit rectangle bound the oscillation of the end trace from its own mean in $L^2(dZ)$ by $C\sqrt r$ times that strip gradient norm. The weight in $L$ is $O(r)$ in reference coordinates and has integral $O(r^2)$ since $z=c(Z+kw/4)$ on the cut. The trace mean is bounded by $C\|v\|_H$. Use the vanishing strip energy for each fixed mode to obtain the second assertion.

## 6. The sign of the direct difference

Let $D_j(w,k)=A(U_j)-\mu_j B(U_j)$, with the same physical trial function for every cut. We will show
$$
 D_j(w,k)-D_j(w,0)=-\mu_j^2 w^3\,\frac{l^3-2l+1}{3}+O(r^4). \tag{5}
$$
Also $D_j(w,0)=O(w^2)$ by (3) since $L=0$ there, and $B(U_j)=2+O(r^2)$. For the latter integrate along the long sides with $U_j(x,\pm wx/2)=f_j(x)+O(w^2)$, subtracting the constant one from $U_j^2$ around the end. The integral of one is precisely the fixed perimeter and $f_j^2-1$ vanishes to second order at 1.

To compute the difference in (5), discard the identical part $s\ge 2l$. In the common $(s,z)$ coordinates replace the end by
$$
 E_k=\{-1/2<z<1/2,\quad l/2-kz<s<2l\}.
$$
Use the same artificial section $s=2l$ for $E_0$ with the untilted lower limit $1/2$. Denote by $\Delta$ the difference of integrals for these two regions. The constant in $B(U_j)$ cancels. After division by $\mu_j^2 w^3$ the difference becomes
$$
 \Delta\left[\int_E|\nabla Q|^2-
  2\int_{\partial E\setminus\{s=2l\}} Q\,dS\right]+O(r l^3).
$$
Indeed Taylor errors in the physical energy and boundary integrals are $O(r^4)$, using physical end area $O(wr)$ and boundary length $O(r)$. To check the geometric replacement, the actual slices have $|z|\le (1-ws)/2$, their endpoints and the cut $z$ endpoints move by $O(r)$, and the cut intercept moves by $O(rl)$. The scaled symmetric difference has area $O(rl)$. On the sides the starting $s$ values move by $O(rl)$ and the length factor is $1+O(w^2)$. On the cut the length factor in $dz$ is exactly $l$. Since $Q,|\nabla Q|^2=O(l^2)$ with derivatives $O(l)$ these changes give the indicated error.

Direct integration gives
$$
 \Delta\int_E4(s^2+z^2)=-\frac{l^3-1}{3}.
$$
For the boundary term use that $Q$ is harmonic with normal derivative one on the sides of the model strip and $1-4kz/l$ on the sloping cut. The artificial section cancels. The extra flux integral is
$$
 \int_{-1/2}^{1/2} [z^2-(l/2-kz)^2]\,(-4kz)\,dz=-l k^2/3.
$$
Green's identity therefore gives the bracket difference $(l^3-1-2lk^2)/3$, as claimed. In particular $l^3-2l+1=(l-1)(l^2+l-1)>0$ for $k\ne0$.

## 7. The correction from the other modes

Let $K=H^{-1}B$, $P_j$ its $H$-orthogonal projection for the mode converging to $\mu_j$, and $S_j$ the inverse of $I-(1+\mu_j)K$ on its complement, extended by zero on the selected mode. These inverses are uniformly bounded for $r$ small by the fixed low-mode gaps. With $V=H^{-1}R_j$ we have the exact identity
$$
 (\nu_j-\mu_j)B(P_j U_j)
   =D_j-\langle V,S_j V\rangle_H.
$$
This follows by orthogonal decomposition of $U_j$, since $(I-P_j)U_j=S_j V$. Moreover $B(P_j U_j)=2+O(r^2)$ by (3)–(4) and §6, and
$$
 \langle V,S_j V\rangle_H=\mu_j^2 E(w,k)+o(r^3),\qquad
 E(w,k)=L(H^{-1}L)\ge0. \tag{6}
$$
Indeed replacing $V$ by $\mu_j H^{-1}L$ costs $O(r^{7/2})$. For any fixed number of modes, the contribution of $S_j-I$ on them is $o(r^3)$ by (4). On the rest the operator norm is as small as desired by first taking the index large and then $r$ small, since $\mu_i\to\infty$, $\nu_i\to\mu_i$ for each fixed $i$, and the eigenvalues are ordered. On the kernel of $K$ it vanishes. This establishes (6) without discarding a possibly leading end correction.

As $E(w,0)=0$, (5)–(6) imply
$$
 \nu_j(w,k)-\nu_j(w,0)
 =-\frac{\mu_j^2}{2}\,Z(w,k)+o(r^3),\quad
 Z(w,k)=w^3(l^3-2l+1)/3+E(w,k). \tag{7}
$$
The $O(r^2)$ error in the denominator costs $O(r^4)$ since $D_j=O(w^2+r^3)$. For $|k|$ bounded below by any positive constant, $Z\asymp r^3$. The same conclusion about the **relative** error in (7) for vanishing $k$ requires the next step.

## 8. Vanishing shear, and matching the first frequency

For small fixed $\kappa>0$, complexify $k$ in $|k|<2\kappa$ using (2) and the fixed reference triangle. With respect to $H(w,0)$, the forms change in operator norm by $O(|k|)$ uniformly in small $w$. In fact in the coordinates $(u_X,u_Z/w)$ the energy coefficients are analytic near $k=0$, uniformly bounded with their derivatives, as follows by inverting the two gradient identities in §4. The cut and side weights are analytic relative to their original sizes. Thus $K$, its isolated projections and the reduced inverses admit uniformly bounded holomorphic continuations there, shrinking $\kappa$ if needed. Use bilinear extensions of the forms. For example the reduced inverse is obtained by adding $P_j$ to $I-(1+\mu_j)K$ before inverting and multiplying by $I-P_j$.

We give details of the uniform order needed for Cauchy estimates. The continuation of $U_j$ uses
$(f_j(x+iy)+f_j(x-iy))/2$. In the fixed $H(w,0)$ norm the trace and thin-strip inequalities above give $\|L\|=O(w^{3/2})$ on the disk, since the weight mean is still $O(w^2)$. The integration by parts expression in (3) continues by analyticity in reference coordinates, and the same Taylor bounds there give $\|R_j-\mu_j L\|=O(w^2)$. Also $B(U_j)=2+O(w^2)$ and $D_j(w,k)-D_j(w,0)=O(w^3)$ on the disk. To verify the last bound directly, integrate over the physical $x$ interval from 0 to $a/(1-kwt)$ with $y=wx t$, $-1/2<t<1/2$, analytically continuing the inner integral. The changing upper limit stays within $O(w)$ of 1. Its contribution to $A$ is $O(w^3)$ since both derivatives there are $O(w)$ and the Jacobian divided by $w$ is $x$. In the boundary integral use the two side endpoints and the affine cut, subtract one, and use $U^2-1=O(w^2)$ near 1. The perimeter identity continues exactly. These estimates justify the same orders without using inequalities on complex regions.

It follows from the exact projection identity that $\nu_j(w,k)-\nu_j(w,0)=O(w^3)$ throughout the disk. The same bound holds for $Z$. Hence the holomorphic error in (7) divided by $w^3$ is uniformly bounded there and tends to zero at each fixed real $k$ by (7). It tends to zero locally uniformly by normal families and the identity theorem. This error is even and vanishes at zero, by reflection and $L(w,0)=0$ (the sign change of $k$ is accompanied by reflection of $z$). Cauchy's estimate on a smaller disk gives an error $o(w^3 k^2)$. Because $Z\ge c w^3 k^2$ on this real disk, (7) now holds with remainder $o(Z)$ along **all** sequences with $k\ne0$ and $r\to0$.

Write $R(w,k)=\nu_2/\nu_1$ and $R_*=\mu_2/\mu_1$. We obtain
$$
 R(w,k)-R(w,0)
   =-R_*(\mu_2-\mu_1) Z(w,k)/2+o(Z(w,k)).
$$
The sharp isosceles comparison triangle must in general have a different width $w_0$. At $k=0$,
$$
 w\partial_w \nu_j(w,0)=o(1),\qquad w\partial_w R(w,0)=o(1).
$$
Indeed complexify $w$ to $wz$ near $z=1$ as in §3. For zero shear the energy is the diagonal reference form with coefficients $1,w^{-2}$. The weights in §4 vary by uniformly small relative amounts for $z$ close to 1. The same holomorphic convergence argument applies, with constant limits. Therefore $w\mapsto w\nu_1(w,0)$ has derivative tending to $\mu_1>0$. If $w_0\nu_1(w_0,0)=w\nu_1(w,k)$ and both shapes degenerate at this end, (7) gives $|w_0-w|\le Cw Z$. The change $R(w_0,0)-R(w,0)$ is $o(Z)$. The strict negative difference thus persists at equal first eigenvalue, excluding simultaneous equality of the second eigenvalue.

## 9. Conclusion

If no finite cutoff worked we could take pairs agreeing through the first $n$ positive modes, for $n$ tending to infinity, and pass to limiting normalized shapes. Nondegenerate pairs are ruled out by §2. The first positive eigenvalue tends to zero at every degeneration by §§3–4, so if one degenerates both do. A degenerating isosceles triangle either has split $1/2$ or has a vanishing short side. Strict monotonicity of the limiting ratio on the entire split interval including its endpoints forces the second triangle to approach the same end. Section 3 rules out the broad end, and §§4–8 rule out the sharp end. This proves the theorem. $\square$

The flat and sharp comparisons are independent of the interior rigidity input. No assertion that two modes suffice in the interior is needed. The supplied finite computations check normalizations and signs only.
