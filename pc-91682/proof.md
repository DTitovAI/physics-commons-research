# A finite bulk-stiffness threshold for the planar disk

Denis Titov · [PC-91682](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91682) · [original proposal, Xiaotian Li](https://github.com/OpenRSI-Foundation/physics-commons/issues/17950)

Put $k=j_{1,1}$, $q=j_{0,1}$, $\lambda=k^2$, where $j_{m,1}$ is the first positive zero of $J_m$. Write $D$ for the unit disk, and set
$$
 U=p(r)e_\theta,\qquad p(r)=\frac{J_1(kr)}{-kJ_0(k)}\quad (r<1),\qquad U=0\quad (r\ge1).
$$
Thus $p>0$ in $(0,1)$, $p'(1)=-1$, $p''(1)=1$. In $D$, $-\Delta U=\lambda U$, and the zero extension is solenoidal.

**Theorem.** There is a finite $a_0>1$ such that for every $a\ge a_0$ and every $v\in H^1(\mathbb R^2;\mathbb R^2)$ with $|\{v\ne0\}|\le\pi$,
$$
 \int |\nabla v|^2+a\int|\operatorname{div}v|^2\ \ge\ \lambda\int |v|^2. \tag{1}
$$
This gives exactly the requested comparison by zero extension on any bounded open set of area $\pi$ and the test $U$ on $D$. No smoothness, connectedness or control of holes is required. The argument does not give a numerical threshold.

This follows the limiting strategy suggested in [Henrot, Lemenant and Privat, §7](https://arxiv.org/abs/2412.06437). Two ingredients are needed. First we answer the planar solenoidal area question of [Henrot, Mazari-Fouquer and Privat](https://arxiv.org/abs/2401.09801) with rigidity in the class of fields. We use the **pointwise** comparison of [Tang and Zhang, version 1, Proposition 7.2 and its proof](https://hexagonmath.org/pdf/2612.02392v1#page=17) (TZ). A stream can take different constant values on different holes, so applying their final clamped area theorem on the original domain is not justified in general. Second we rule out sequences converging to the swirl by a boundary estimate on the fields, with no shape derivatives. All areas of nonzero sets are essential areas.

## 1. A Dirichlet inequality with inactive plateaus

Let $F\ge0$ be in $H^1(\mathbb R^2)$, positive a.e. on a measurable set $S$ of area $0<s_0<\infty$, with $\nabla F=0$ a.e. off $S$. Then
$$
 \int |\nabla F|^2\ge \frac{\pi q^2}{s_0}\int_S F^2. \tag{2}
$$
Equality forces $S$ to be a disk up to null sets.

Here are details allowing even singular distributions of values. For $t>0$ put $m(t)=|S\cap\{F>t\}|$, $M(t)=|\{F>t\}|$. Use $h=-m'$ for the a.e. derivative with sign reversed. The measure $-dm$ on positive levels is the pushforward of area on $S$. By Sobolev coarea the energy has density $e(t)$ given by the level integral of $|\nabla F|$ on the reduced boundary of $\{F>t\}$. The integral of $1/|\nabla F|$ there is at most $h(t)$ a.e., by coarea on the noncritical set, contained a.e. in $S$. In fact the portions off that set have zero length for a.e. level, again by coarea. Cauchy–Schwarz and planar isoperimetry give
$$
 e(t)h(t)\ge {\rm Per}(\{F>t\})^2\ge 4\pi M(t)\ge 4\pi m(t).
$$
In particular $0<h<\infty$ a.e. below the essential supremum, and there $m>0$ a.e. (a zero tail of $m$ has $h=0$).

Choose $s_*>s_0$, $\gamma=\pi q^2/s_*$ and
$$
 y(s)=J_0(q\sqrt{s/s_*}),\qquad H(s)=-4\pi s\,y'(s)/y(s).
$$
On $[0,s_0]$, $H(0)=0$ and $H'=\gamma+H^2/(4\pi s)$ with the continuous interpretation at zero. Write $L=e-4\pi m/h\ge0$ on nonempty levels, zero elsewhere. Completing a scalar square gives
$$
 e\ge L+2tH(m)-t^2 H(m)^2 h/(4\pi m).
$$
Integrate, using $\int 2tH(m)\,dt=\int t^2(-dH(m))$. The boundary terms vanish since $H(m)\le C m$ and $t^2m(t)\to0$ at infinity. The absolutely continuous part of $-dH(m)$ has density $H'(m)h$. Its singular part dominates $\gamma$ times that of $-dm$, because $H(s)-\gamma s$ is nondecreasing. These operations are integrable since $\int t^2(-dm)=\int_S F^2$. Consequently the energy is at least $\int L+\gamma\int_S F^2$. Let $s_*\downarrow s_0$. Equality forces $L=0$ a.e., hence $M=m$ and equality in isoperimetry at almost every nonempty level. Taking good levels down to zero gives nested disks modulo null sets. Their centers converge since displacements are bounded by differences of radii. Their union agrees with $S$ a.e. This proves (2).

## 2. The solenoidal comparison

For every nonzero divergence-free $v\in H^1(\mathbb R^2;\mathbb R^2)$ supported in measure on area $s<\infty$, we claim
$$
 s\|\nabla v\|_2^2\ge \pi k^2\|v\|_2^2. \tag{3}
$$
Take $s=|\{v\ne0\}|$. There is a real $H^2$ stream $\psi$ with $v=\nabla^\perp\psi$, using counterclockwise rotation. Indeed a local Sobolev potential exists globally on the plane by the Poincaré lemma. Its gradient belongs to $L^1$ by the area bound. Subtracting a constant puts the potential in $L^2$, by the scale-independent $W^{1,1}$ Sobolev–Poincaré inequality on expanding disks (take a convergent subsequence of the subtracted means, bounded on the unit disk).

Set $Q=\|\nabla v\|_2^2/\|v\|_2^2$ and $W(x)=\psi(x/\sqrt Q)$. Then $\|D^2W\|_2^2=\|\nabla W\|_2^2$, and $S=\{P=|\nabla W|>0\}$ has area $Qs$. Use the profiles $f,b,G$ and positive constant $K$ of TZ, with the parity extensions in their §7. Put $F=P f(W/P)$ for $P>0$, with their Lipschitz extension $F=|W|/(1-J_0(k))$ for $P=0$. The profile $f$ is positive, including at zero by its endpoint ratio. We need the following version of their comparison:
$$
 \int |\nabla F|^2-\frac{q^2}{k^2}\int_S F^2
 \ \le\ K\int (|D^2 W|^2-P^2)=0. \tag{4}
$$

For precision, use the algebraic inequality on pp. 18–19 of TZ. At $P>0,\ W\ne0$, the density $K(|D^2W|^2-P^2)-|\nabla F|^2+(q^2/k^2) F^2$ becomes nonnegative on adding
$$
 \operatorname{div}(P b(W/P)\nabla W)
       + \operatorname{cof}(D^2W):D\Psi,\qquad
 \Psi=G(W/P)\nabla W .
$$
This is their positive semidefinite matrix identity on the first and second derivatives. It applies a.e. by the Sobolev chain rule. The set $W=0,\ P>0$ is null by locality. By TZ Lemma 7.1 and the Lipschitz estimates in the proof of Proposition 7.2, $F$, $P b(W/P)$ and $\Psi$ (zero for the latter when $P=0$) are $H^1$ compositions vanishing at zero input. The first vector field is thus $W^{1,1}$ and its divergence integrates to zero. The second integral vanishes by distributional row divergence of the cofactor and $H^1$ density, since the two-dimensional cofactor is linear in the $L^2$ Hessian. Almost everywhere on $S^c$ the Hessian vanishes by locality on each first derivative. Also $\nabla F=0$ there by the Lipschitz chain bound. Both added terms vanish there. Thus integrating the pointwise estimate **on $S$** retains both cancellations and proves (4).

Applying (2) and cancelling $\int_S F^2>0$ proves (3). At equality the active set of $v$ is a disk a.e. After scaling and translation to $D$, $v$ belongs to $H^1_0(D)$ by zero extension and the trace theorem. The mode calculation below shows that equality with this zero trace forces a multiple of $U$.
## 3. The limiting disk form

Suppose $w\in H^1(D;\mathbb R^2)$ is solenoidal, with trace $\alpha e_\theta$ and $\int_{\partial D}\alpha=0$. Then
$$
 \int_D |\nabla w|^2+\int_{\partial D}\alpha^2
  =\int_D|\operatorname{curl}w|^2
  \ \ge\ \lambda\int_D |w|^2. \tag{5}
$$
The equality space is spanned by $U,\partial_1 U,\partial_2 U$ inside $D$.

Indeed $w=\nabla^\perp h$ with $h\in H^2(D)\cap H^1_0(D)$, since its stream has constant trace. The first identity follows by integrating $(\Delta h)^2-|D^2h|^2$ as the divergence of $\operatorname{cof}(D^2h)\nabla h$. The boundary term is $(\partial_r h)^2$ on the unit circle by differentiating the zero trace twice tangentially. Approximation by smooth zero-trace functions follows by solving Dirichlet problems with smooth approximations to $\Delta h$.

Split $h$ into radial and nonradial components, orthogonal for the two forms $\int|\Delta h|^2,\int|\nabla h|^2$. On the nonradial component, Dirichlet spectral expansion gives the bound immediately, with equality only on the first angular harmonics $J_1(kr)\cos\theta,J_1(kr)\sin\theta$. Indeed the angular potential in the radial quotient is $m^2/r^2$, strictly increasing with $|m|\ge1$. For the radial component $h_0$, $z=h_0'$ vanishes at 1 by the mean condition. The corresponding field $ze_\theta$ has zero trace, so its energy is $2\pi\int_0^1(z'^2+z^2/r^2)r\,dr$, again the angular-one Dirichlet quotient against $2\pi\int_0^1 z^2r\,dr$. Equality requires $z$ proportional to $p$. The two angular-one streams are proportional to derivatives of the radial stream for $U$. Their normal traces as stream derivatives are independent first harmonics since $J_1'(k)\ne0$. In particular only the swirl survives under zero field trace.

## 4. Compactness before linearization

If (1) fails for arbitrarily large $a$, take $a_j\to\infty$ and strict counterexamples $v_j$ normalized to $\|U\|_2$. Enlarge their active sets measurably to sets $S_j$ of area exactly $\pi$, with indicators $\chi_j$. The fields are bounded in $H^1$, and their divergences tend to zero in $L^2$.

We detail compactness modulo translations. Extract weak $H^1$ limits of translates, with strong local $L^2$ convergence. Each profile is solenoidal. For any finite collection with mutually divergent centers, their nonzero areas sum to at most $\pi$ by local a.e. convergence and disjoint balls, and the squared norms and squared gradient norms are separately subadditive relative to the limiting totals by weak convergence. Here and below pass to subsequences for the totals.

For clarity, all the mass can be accounted for this way. Subtract each recentered profile and choose the next unit square where the residual $L^2$ norm is at least half its limiting supremum over unit squares, along a subsequence realizing that limsup. Earlier centers recede by strong local convergence. The squared norms of the extracted profiles are summable by the Hilbert norm splitting, so the successive limsup concentrations go to zero (or the process stops with zero concentration). On the unit tiling,
$$
 \|f\|_4^4\le C\sup_Q\|f\|_{L^2(Q)}^2\,\|f\|_{H^1}^2
$$
by the two-dimensional interpolation inequality on each square. The residual vanishes outside a set of area at most $2\pi$, by the profile area bound. Thus its limiting $L^2$ norm tends to zero too. These are iterated limits, first in the subsequence for each finite extraction and then in the number extracted.

Each nonzero profile has gradient quotient at least $\lambda$ by (3), strictly greater unless its area is $\pi$. The total energy budget forces equality and a single profile. Thus $v_j$ converges strongly in $H^1$ to $U$ after translation and sign. The sets $S_j$ converge in measure to $D$ since $U\ne0$ a.e. there and the areas agree. Choose the translations to maximize the $L^2$ correlation with $U$. Such maxima exist by decay at infinity, and adjust the centers by $o(1)$ since the autocorrelation has a strict unique maximum at zero. Differentiability of translations of $U$ in $L^2$ gives
$$
 \langle v_j-U,\partial_i U\rangle=0,\qquad
 2\langle v_j-U,U\rangle=-\|v_j-U\|_2^2. \tag{6}
$$

## 5. An exact boundary comparison

Use row gradients for vector fields. Extend the gradient rather than the displacement for the following comparison:
$$
 M=\begin{cases}\nabla U&r<1,\\
 -e_\theta\otimes e_r/r&r\ge1 .
 \end{cases}
$$
It is bounded, continuous and trace-free. Its row divergence equals $-\lambda U$ distributionally, since the exterior rows are radial fluxes of strength constant along each ray and the normal traces match. Integration against $v_j$ is legitimate even for unbounded supports by cutoffs, since both $v_j$ and $\nabla v_j$ are integrable by their support areas. Write $\chi=1_D$, $G_j=\nabla v_j-\chi_j M$, $g=1-|M|^2$. Completing the square gives
$$
 \|G_j\|_2^2+a_j\|\operatorname{div}v_j\|_2^2+
 \int(\chi_j-\chi)g
 < \lambda\|v_j-U\|_2^2. \tag{7}
$$
Indeed $\chi_j\nabla v_j=\nabla v_j$ a.e., and the two constant area terms cancel.

Put $\rho=\min\{|r-1|,1\}$, $b_j=\int\rho|\chi_j-\chi|$,
$\delta_j^2=b_j+\|v_j-U\|_2^2$ and $w_j=(v_j-U)/\delta_j$. Then $\delta_j>0$ tends to zero. We have $|g|\le C\rho$, with
$$
 g=2(r-1)+O((r-1)^2)
$$
on both sides since $|M|^2=p'^2+p^2/r^2$ inside. Also $g<0$ near zero by $2p'(0)^2>1$ (indeed $J_0^2+J_1^2$ decreases with derivative $-2J_1^2/r$, and the sum at 2 is below $1/2$ by the alternating series $0<J_0(2)<0.23$, $0<J_1(2)<0.58$, with $2<k$). In particular (7) gives bounds on $G_j/\delta_j$ in $L^2$ and $\operatorname{div}w_j\to0$ in $L^2$.

### Compactness through the layer

Use
$$
 \nabla w_j=G_j/\delta_j+M(\chi_j-\chi)/\delta_j. \tag{8}
$$
Away from the unit circle the second term is bounded in $L^2$ on each fixed separated region by the moment $b_j$, and tends weakly to zero by convergence in measure of the sets. Thus there is local strong $L^2$ convergence off the circle along a subsequence. Outside any larger disk of radius $1+\eta$ the $L^2$ norm tends to zero by the $H^1$ bound there, the $L^4$ embedding and vanishing area.

In $1/2<r<3/2$ the angular $L^2$ norm of
$\int_{1/2}^{3/2}|\chi_j-\chi|\,dr/\delta_j$ is bounded. In fact on either side a length $l$ costs at least $l^2/2$ in the unweighted first distance moment, and $r\ge1/2$. Integrate (8) along rays, using Cauchy–Schwarz on its first term and starting from the trace at $r=1/2$ bounded by the separated $H^1$ estimate. This bounds $\|\sup_{1/2<r<3/2}|w_j(r,\cdot)|\|_{L^2(d\theta)}$ uniformly. Hence the squared mass in a strip of width $2\eta$ is $O(\eta)$ uniformly. We conclude
$$
 w_j\longrightarrow w\,1_D\quad\text{strongly in } L^2(\mathbb R^2),\qquad
 w\in H^1(D),\qquad \liminf_j\|G_j/\delta_j\|_2^2\ge\int_D|\nabla w|^2
$$
by exhaustion. The limit is solenoidal and satisfies the three limiting orthogonalities in (6).
### The price of the jump

For fixed $0<\eta<1/2$ use the two nonnegative functions
$$
 l_{j,+}=\delta_j^{-1}\int_1^{1+\eta}\chi_j r\,dr,\qquad
 l_{j,-}=\delta_j^{-1}\int_{1-\eta}^{1}(1-\chi_j)r\,dr.
$$
They are bounded in angular $L^2$ by the preceding first-moment estimate. Their weak limits $l_+,l_-$ after extraction are independent of $\eta$ because changing the fixed strip costs $O_\eta(\delta_j)$ in scaled $L^1$ away from the circle. Use a countable sequence $\eta\downarrow0$. Let $\alpha=l_+-l_-$. Equal areas give $\int\alpha\,d\theta=0$. The last term of (8) tends in distributions to
$-\alpha e_\theta\otimes e_r\,d\theta$ on the circle. Indeed the scaled absolute area is bounded and concentrates there, and $M$ is continuous. Comparing the boundary term in the derivative of the zero extension identifies the trace of $w$ as $\alpha e_\theta$.

On this strip use $s=|r^2-1|/2$ on each side. Then $|ds|=r\,dr$ and $|g|\ge(2-C\eta)s$ with the correct sign. Filling the smallest values of $s$ first gives
$$
 \delta_j^{-2}\int_{|r-1|<\eta}(\chi_j-\chi)g
 \ge (1-C'\eta)\int (l_{j,+}^2+l_{j,-}^2)\,d\theta .
$$
Outside the strip the only possible adverse term comes from removed points in a compact inner annulus where $|U|$ is bounded away from zero. For fixed $\eta$ this costs $o(1)$ after division by $\delta_j^2$, since $w_j=-U/\delta_j$ there on removed points and the strong $L^2$ convergence gives uniform integrability of $|w_j|^2$. Weak lower semicontinuity and then $\eta\downarrow0$ give
$$
 \liminf_j\delta_j^{-2}\int(\chi_j-\chi)g\ge\int(l_+^2+l_-^2)\,d\theta\ge\int\alpha^2\,d\theta. \tag{9}
$$

An alternative check of the sharp coefficient in (9) is to subtract $2\delta_j h(\theta)(\chi_j-\chi)$ from the integrand before scaling, for smooth bounded $h$. On the strip the most adverse choice removes or adds the points where the new coefficient has reversed sign, on just one side per ray. Since $|g|=2s+O(s^2)$ this costs $\int_0^{\delta_j|h|}(2\delta_j|h|-2s)\,ds+O_h(\delta_j^3)=\delta_j^2 h^2+O_h(\delta_j^3)$ per ray. The resulting lower bound $\int (2h\alpha-h^2)$ gives the same squared trace by duality.

The limit $w$ cannot be zero. Otherwise $b_j/\delta_j^2\to1$. On a fixed compact inner annulus away from the center and edge the entire removed area would be $o(\delta_j^2)$ by the same argument. On the rest of the plane $(\chi_j-\chi)g\ge c\rho|\chi_j-\chi|$ for some $c>0$, by the strict signs near zero and the edge and the explicit exterior formula. This contradicts (7) divided by $\delta_j^2$.

Finally (7)–(9) imply
$$
 \int_D|\nabla w|^2+\int_{\partial D}\alpha^2\le \lambda\int_D |w|^2 .
$$
By (5) and (6) this forces $w=0$, the final contradiction. This proves (1) for all sufficiently large finite stiffnesses.

## Scope

The conclusion is existential, as in the question. The solenoidal comparison is two-dimensional. It uses the profile estimates of TZ, with the active-area argument and the entire moving-set comparison supplied here. The proof makes no identification of eigenfunctions on general perforated sets with clamped scalar eigenfunctions.
