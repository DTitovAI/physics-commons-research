# An upper bound for the cylinder entanglement function in five-dimensional Einstein walls

[PC-91538](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91538) · [question proposed by Xiaotian Li](https://github.com/OpenRSI-Foundation/physics-commons/issues/15279)

## Result and conventions

In the two-ended setting of the question,
$$
                    C(R)\le b_{\rm UV}=\frac{\pi\ell_{\rm UV}^3}{16G_5} .       \tag{1}
$$
The statement concerns the indicated differentiability points and existing limits. The argument gives an upper bound, without requiring monotonicity or a unique surface. It proves the instance of [Jokela, Kastikainen, Nunez, Penín, Ruotsalainen and Subils, (2.33)–(2.34)](https://arxiv.org/abs/2505.14397) specified by the question. It makes no assertion about general field theories, higher derivative gravities or the gapped endpoints outside these hypotheses.

Use the inward conformal distance $z=\int_u^\infty e^{-A(v)}dv$ and $w(z)=e^{-A(u)}$. On the spatial slice the metric is $w^{-2}$ times the flat metric. With derivatives now in $z$,
$$
 w(0)=0,\qquad w'=A'(u),\qquad w''=-A''(u)/w\ge0,\qquad
 0<1/\ell_{\rm UV}\le w'\le 1/\ell_{\rm IR}<\infty .
$$
Write $h=w'/w$, $g=(z/w)^3$, $g_0=\ell_{\rm UV}^3$. In particular $zh\ge1$, $zh\to1$ at zero, $h'\ge-h^2$, $g'\le0$ and $g(0)=g_0$. We use regularity of the wall in its interior (twice continuous differentiability of $A$ suffices with the derivative convention below). No power series, or derivative rate of approach to either fixed point, will be needed.

Remove the factor $2\pi/(4G_5)$ from the entropy per axial length. Use a common radial cutoff $z=e>0$, first imposing radius $R$ at that cutoff. Denote the minimum in these units by $S_e(R)$, and put $D_R=R\partial_R$. We prove
$$
 {\cal C}_e(R)=\tfrac R2(D_R^2-1)S_e(R)\le g_0/8+o(1)                     \tag{2}
$$
locally uniformly at differentiability points, as well as the corresponding upper bound on the limiting second derivative as a distribution. We then identify the UV limit and treat the prescription with anchoring at $z=0$ and subsequent truncation. Changing to any common monotone radial parameter just relabels $e$.

## 1. Why a minimizing cap suffices

The following reduction concerns the infimum over all homologous surfaces. Slice a homology region by the axial coordinate. Coarea, with the Euclidean area weighted by $w^{-3}$, bounds the cost from below by the integral of the slice costs. The axial product of a slice realizes equality per unit length. One can equivalently use a periodic axial interval.

In a slice let $V(z)$ denote the planar area of the region at depth $z$. At regular levels of a smooth surface the lateral cost per $dz$ before weighting is $\int\sqrt{1+v^2}\,dl$, with $v$ signed normal speed of the plane curves. Their total length is at least $\sqrt{4\pi V}$ and $\int v\,dl=V'$. The triangle inequality bounds that cost below by $\sqrt{4\pi V+(V')^2}$. Concentric discs of radius $r=\sqrt{V/\pi}$ realize the bound. Horizontal parts cost at least the absolute area change, also attained by the disc construction.

For clarity, this argument extends to nonsmooth levels. In the Euclidean slice the pushforward to $z$ of the vector consisting of the magnitude of the planar normal and the signed vertical normal, multiplied by perimeter measure, has components $P(z)dz$ and $\pm dV$ by slicing and the divergence theorem. Its variation is bounded by the pushed-forward perimeter. Use the planar isoperimetric bound for $P(z)$ in the absolutely continuous part and $|dV_{\rm sing}|$ in the singular part. The area profile is locally BV, as follows also by testing vertical flux on finite slabs with expanding planar cutoffs, starting with the finite anchor disc. This estimate allows completion of jumps by horizontal segments. Equivalently, on compact slabs the parametrized graph of $V$ has length integrand $\sqrt{4\pi V\,dz^2+dV^2}$. Away from $V=0$ it changes variables to $2\pi r\sqrt{dz^2+dr^2}$. Stop at the first zero, or take the limit to it. These are the usual coarea and finite-perimeter versions of the same lower bound. Noncompact tails can be kept in the comparison.

We have reduced the cost to weighted curve length
$$
                    \int w(z)^{-3} r\sqrt{dz^2+dr^2}.                    \tag{3}
$$
The curve starts at $(e,R)$ and can end at the axis or escape to infinite depth. Taking the running minimum of radius and running maximum of depth cannot increase length, since both the weight and the coordinate variations decrease. Thus we can take $r$ nonincreasing and $z$ nondecreasing. These replacements are applied to absolutely continuous parametrizations on finite pieces. Arbitrary continuations on the axis cost zero.

For existence parametrize by $z-e+R-r$, extending on the axis if needed. Both coordinates are 1-Lipschitz. Compactness on bounded intervals and lower semicontinuity of weighted length give a minimizer. The same infimum is obtained with unrestricted curves, so before the axis an interior segment is a smooth geodesic in a positive smooth weight. No initial interval on $z=e$ is minimizing, since an inward bump reduces its cost to first order. In Euclidean arclength the two momenta $w^{-3}r\dot r$ and $w^{-3}r\dot z$ have derivatives $w^{-3}>0$ and $-3h w^{-3}r<0$. Combined with monotonicity these make both coordinates strictly monotone with nonzero speeds in the interior.

Use $z$ as parameter and write
$$
 s=-r'>0,\quad p=s/\sqrt{1+s^2},\quad H=rs,\quad F=r\sqrt{1+s^2}=\sqrt{r^2+H^2}.
$$
The Euler equation gives
$$
 (w^{-3}r p)'=-w^{-3}\sqrt{1+s^2},\qquad
 s'=(1+s^2)(3hs-1/r).                                                     \tag{4}
$$
If the end went to infinity we would have $R\ge r p\ge w(z)^3\int_z^\infty w^{-3}dt\ge c z$ for a constant $c>0$, an impossibility. Thus it is a cap at some finite $T$. In inverse coordinates $z=z(r)$ put $v=z_r/\sqrt{1+z_r^2}$. Its equation is
$$
 (r v)_r=-3r h(z)\sqrt{1-v^2},\qquad z_r=v/\sqrt{1-v^2}.                  \tag{5}
$$
The integration constant at zero vanishes since $|v|\le1$. It follows first that $v=O(r)$, then $v/r\to-3h(T)/2$. In particular $H(T)=2/(3h(T))$. The integrated system starting at $z(0)=T$ gives the unique regular cap locally, with smooth dependence on the tip for a smooth wall. Indeed integration of the first right side divided afterwards by $r$ has Lipschitz constant $O(r)$ on a short interval with $|v|\le1/2$, as does integration of the second. This also gives $C^1$ dependence for $h\in C^1$.

## 2. A sign and a boundary coefficient

Set $\chi=3hH$. Direct differentiation gives
$$
 (r^2)'=-2H,\quad H'=\chi-1+s^2(\chi-2),\quad
 F'=s\sqrt{1+s^2}\,(\chi-2).                                              \tag{6}
$$
Whenever $\chi\ge2$ we have
$$
 \chi'\ge -h\chi+3h(\chi-1)=h(2\chi-3)>0.
$$
Such a value before the tip could not approach the tip value 2. Therefore
$$
              0<H<2/(3h)\le 2z/3,\qquad F'<0\quad(e\le z<T).            \tag{7}
$$
In particular the graph has finite initial slope. The same bounds continue any regular tip solution backwards to zero. Positivity persists since the derivative at $H=0$ would be $-1$. Radius stays finite by $(r^2)'=-2H$, and positive away from the tip.

Throughout, $w$ is between two positive multiples of $z$. From (4), $H\ge r p\ge c z$ on $z\le T/2$ by integration up to $2z$. Thus $R^2\le 2(T^2-e^2)/3$, and $T\le C(R+e)$ by integrating the lower bound (or using $T<4e$). Constants may depend on the wall's endpoint slopes. On compact positive $R$ ranges all relevant tips stay in a compact positive interval when $e$ is small.

At the cutoff,
$$
 H(e)=e/2+o(e),\quad s(e)=e/(2R)+o(e),\quad
 s'(e)=1/(2R)+o(1),\quad F'(e)/e=-1/(4R)+o(1).                          \tag{8}
$$
Indeed integrate (4) to the tip. For $z$ small, $s=O(z)$ uniformly by (7) and the lower radius bound there. The integral away from zero is uniformly bounded since $\sqrt{1+s^2}\le1+s$ and the total radius change is bounded. Then $e^2\int_e^T w^{-3}\sqrt{1+s^2}\,dz\to g_0/2$. The remaining assertions follow from (4) and (6). The same estimates give $e^2 S_e(R)=g_0 R/2+o(1)$.

## 3. Comparison by dilation

Fix **any** minimizing cap, continuing it slightly before $e$. Dilate both coordinates by $t=\exp(l)$ and cut at the same depth $e$. This gives competitor radius and cost
$$
 Q(l)=t r(e/t),\qquad
 P(l)= t^{-1}\int_{e/t}^{T} z^{-2} F(z)g(tz)\,d\log z .
$$
In particular $F$ is evaluated on the original cap up to its original tip. Thus $S_e(Q(l))\le P(l)$ with equality at zero. At zero
$$
 Q'=R+e s,\qquad Q''=R+e s-e^2 s'.
$$
At a differentiability point the first variation of (3) gives $S_e'=w(e)^{-3}R p(e)$, also obtained by varying only a short initial segment. In particular $e^2 S_e'\to g_0/2$.

Put $D=z\partial_z$. Differentiate the displayed cost twice and integrate by parts once. The exact identity is
$$
 P''(0)-P(0)=
 -g(e)\frac{F'(e)}{e}
 +\frac{F(T)}{T^2}Dg(T)
 -\int_e^T \frac{F'(z)}{z}Dg(z)\,d\log z .                               \tag{9}
$$
For example, with $f=z^{-2}F$, differentiating $tP$ produces the lower endpoint term $f(e/t)g(e)$. In the second derivative the term $f(e)Dg(e)$ cancels the lower endpoint from integrating $f D^2g$. The remaining combination is $(D+2)f=F'/z$. The integration is legitimate up to the cap since $F$ decreases to its finite tip value. Both corrections after the first term of (9) are nonpositive by (7) and convexity of $w$.

Write $\theta=R^2/(Q')^2$. Comparison at a twice differentiable point now gives
$$
 (D_R^2-1)S_e
 \le \theta[P''(0)-P(0)]
 +(\theta-1)(S_e-R S_e')+\theta (R-Q'')S_e'.                           \tag{10}
$$
Since $\theta-1=O(e^2)$, $R-Q''=o(e^2)$ and $S_e-R S_e'=o(e^{-2})$, equations (8)–(10) give (2). In particular the cutoff movement has been included before taking any limit.

The same upper bound holds distributionally, with an error uniform on each compact positive interval. At each fixed small $e$ the function $S_e$ is locally semiconcave. Indeed the dilation competitors above are smooth upper supports on a uniform neighborhood with bounded second derivatives for that $e$, using the compact tip bounds, the backward continuation and $Q'(0)>0$. Taking centered differences gives the semiconcavity inequality. In one dimension subtracting a quadratic then gives a concave function locally. Its second derivative has nonpositive singular part and its ordinary second derivative exists almost everywhere. Thus (10) bounds the distribution, including at changes of the minimizing branch.

## 4. Finite parts and the anchor convention

This section supplies the regularity and limit details used to compare (2) with the UV limit **defined in the question**. A fixed-point substitution into the metric alone need not justify interchanging two radius derivatives and a limit.

For a cap shot from $T$, denote the radius at zero by $X=X(T)$ and its (dimensionless) cost integrated from $e$ to $T$ by $A_e(T)$. Use the common functions
$$
 J(z)=\int_z^\infty w(t)^{-3}dt,\quad H_0=w^3 J,\quad
 I(z)=\int_0^z H_0(t)\,dt,\quad B(z)=H_0^2/2-I(z),\qquad
 K(e)=\int_e^1 w^{-3}B\,dz.                                              \tag{11}
$$
The reference depth 1 is arbitrary. We have $H_0\sim z/2$, $I\sim z^2/4$, $B\sim-z^2/8$ and $I(e)J(e)\to g_0/8$.

For tips in a compact positive interval, with errors uniform as $z\downarrow0$,
$$
 \begin{split}
 H&=H_0+O(z^3(1+|\log z|)),\\
 r&=X-I/X+O(z^4(1+|\log z|)),\\
 F&=X+B/X+O(z^4(1+|\log z|)),\\
 A_e(T)&=XJ(e)+K(e)/X+W(T)+O(e^2(1+|\log e|)).
 \end{split}                                                             \tag{12}
$$
Here $W$ denotes the finite remainder. Indeed $H_0'=3hH_0-1$. Divide the equation for $H-H_0$ by the integrating factor $w^3$. Its resulting derivative is $(H/w)^2(3hH-2)/(w r^2)=O(1/z)$ by (7) and the uniform lower bound for $r$ near zero. Integrate and use $F^2=r^2+H^2$. This proves (12), including convergence of the remainder.

We give some details about differentiating these expansions and distinguishing caps. Put $Y=r^2$, $N_z(x)=x^2(3hx-2)$ and choose $L'(z)=N_z(H_0)/w^3$, $L(1)=0$. Let
$$
 P_*=(H-H_0)/w^3-L/Y .
$$
Then
$$
 Y'=-2H,\quad H=H_0+w^3(P_*+L/Y),\quad
 P_*'=\frac{N_z(H)-N_z(H_0)}{w^3 Y}+\frac{L Y'}{Y^2}.                    \tag{13}
$$
Initially $P_*=O(1+|\log z|)$ by (12). As $N_z'=O(z)$ on arguments $O(z)$, the right side for $P_*'$ is $O(z(1+|\log z|))$. Thus $P_*(0)$ exists. On bounded sets of $P_*$ with $Y$ bounded away from zero the right sides and their first two derivatives in the dependent variables have integrable bounds at zero. This follows by factoring $H-H_0=w^3(P_*+L/Y)$, with $L=O(1+|\log z|)$. The integral equations give unique solutions and smooth dependence on the initial pair $(X,P_*(0))$ by successive differentiation and Gronwall's inequality. This justifies the corresponding derivative bounds for the small-$z$ remainders in (12), using this pair as parameters. Away from zero use ordinary continuation and (5) near the tip, integrating the cost there in the radius coordinate. In particular these expansions hold with the available tip derivatives.

For two caps with the same $X$ their $P_*(0)$ differ, since identical initial pairs would give the very same cap. Denote this difference by $\Delta P$. Equations (12)–(13) give
$$
 \Delta H=w^3(\Delta P+o(1)),\quad
 \Delta r=-\frac{z^4}{4g_0 X}\Delta P+o(z^4),\quad
 \Delta F=\frac{z^4}{4g_0 X}\Delta P+o(z^4).                              \tag{14}
$$
The sign in the last expression comes from adding the negative radius term to the positive term from $H^2$ before taking a square root. The same formulas hold as derivatives with respect to $P_*(0)$ at fixed $X$ with $\Delta P$ replaced by 1. The map $T\mapsto (X,P_*(0))$ is an immersion. At a fixed small positive radius near the tip, $z_T$ in (5) is near 1. Transition between a constant-radius and a constant-depth section of the phase curves is locally invertible by strict monotonicity and uniqueness. The flow of (13) down to zero is likewise invertible. In particular at a critical point of $X(T)$ the tip derivative of $P_*(0)$ cannot vanish.

### Minimizing after subtraction

The functions
$$
 S_e(R)-R J(e)-K(e)/R
$$
converge locally uniformly to
$$
 S(R)+g_0/(8R),\qquad S(R)=\min_{T:X(T)=R} W(T).                         \tag{15}
$$
We include the compactness argument. At a minimizing tip $R=r(e,T)$, (12) gives $X=R+I(e)/R+O(e^4(1+|\log e|))$. Substitution proves the lower limit by compactness of the tips, including existence of a cap over each $R$. The subtracted functions are locally equi-Lipschitz. Indeed at differentiability points their derivatives are bounded by (4) and (12)–(13). Explicitly,
$$
 w^{-3}r p=J+L/Y+P_*(z)-H^3/(2w^3Y)+O(z^2),\qquad L(z)+K(z)=O(1).
$$
For the latter bound, $B'=H_0(3hH_0-2)$, so $(L+K)'=w^{-3}(H_0 B'-B)$. More directly,
$$
 (JB)'=-w^{-3}B+J B'=K'+L',
$$
and $JB$ is bounded. The derivative bound integrates by local semiconcavity for each fixed $e$. For the reverse limit take any cap with $X=R$, use it as a competitor at radius $r(e,T)$, and use equi-Lipschitz continuity to return to $R$. This proves (15) and local uniformity. This also identifies the usual prescription of selecting the least regular extremal area at the conformal boundary. For a disc profile anchored at zero and stationary in the interior the tip equations above still apply, and the finite part is $W$. For a general regular stationary surface one can first compare at $e$ by slicing. To see the endpoint matching explicitly, in a boundary collar use the normal graph $\rho(z,\theta,x_3)$ over the cylinder. The local area density apart from $w^{-3}$ is
$$
 \rho Q,\qquad Q^2=1+\rho_z^2+\rho_{x_3}^2+\rho_\theta^2/\rho^2.
$$
The equation for $w^{-3}\rho\rho_z/Q$ has $z$ derivative equal to $w^{-3}$ times
$$
 Q-\rho_\theta^2/(\rho^2 Q)
 -\partial_{x_3}(\rho\rho_{x_3}/Q)-\partial_\theta(\rho_\theta/(\rho Q)).
$$
For a regular boundary graph with its constant Dirichlet value and continuous derivatives through second order, the bracket is bounded. Integration first gives $\rho_z=O(z)$ and then, as the bracket tends to 1, $\rho=R-z^2/(4R)+o(z^2)$. This holds uniformly on a compact axial period. Thus the equal-area radius of each slice at $e$ is $R-I(e)/R+o(e^2)$. Applying the finite-cutoff lower bound to each such radius and using (15) cancels the extra $g_0/(8R)$ term. A least cap attains the resulting finite part. Equality also forces no axial tilt and equality in the planar perimeter bound on every interior slab, since any fixed positive excess there survives the limit. Equality in the speed inequality fixes the disc center (a moving center gives a nonconstant normal speed). This collar argument explains the conventional regular-surface implementation. The finite-cutoff minimization and its limit (15) do not need boundary regularity of unregulated competitors. In particular no choice of a finite local term proportional to $1/R$ affects the differential expression.

Since $R$ and $1/R$ are killed by $D_R^2-1$, (2) and (15) imply
$$
                    \tfrac R2(D_R^2-1)S\le g_0/8                        \tag{16}
$$
as distributions on the open half-line. This also bounds the ordinary expression wherever $S$ is twice differentiable. For instance, pass to $\log R$, subtract a smooth particular solution of the equality and use the one-dimensional second derivative bound, or test against shrinking nonnegative smooth kernels at the point of the second-order Taylor expansion.

### Twice differentiable branches for a wall of class $C^2$

For a cap anchored at zero and then truncated, existence of two derivatives almost everywhere needs justification even though the asserted ordinary bound concerns existing limits. We use the reparametrization from [u9lyfish’s regularity argument, part 2 of the review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15532#issuecomment-8235617013). Only the local regularity part of that argument is used here.

Near a tip $T$ set $t=r^2$, $Z=z$, $U=v/r$, $\psi=(1-tU^2)^{1/2}$. By (5),
$$
 Z_t=\frac{U}{2\psi},\qquad (tU)_t=-\frac32 h(Z)\psi,\qquad
 Z(0,T)=T,\quad U(0,T)=-\frac32 h(T).
$$
On a short common interval about any fixed tip, $U<0$, $Z_T>0$, and $\psi>0$. The equations in integrated form give $C^1$ dependence on $T$. Indeed, insert the integral for $Z$ into the average giving $U$. Its derivative in the continuous unknown $U$ has norm $O(t)$ on the short interval, since $Z$ is an integral and $\psi_U=-tU/\psi$. The fixed point and its $T$ derivative are continuous up to zero. Also $Z_t$ is continuous there. The integrand in the average has an expansion through first order in $t$ with continuous coefficients and locally uniform remainder $o(t)$. Subtracting the average from the integrand and dividing by $t$ shows continuity of $U_t$ up to zero.

Set $m=t U_T/Z_T$. Differentiating at $t>0$ and using (5) gives
$$
 m_t=-\frac32\psi h'(Z)+\frac{3h(Z)U}{2\psi}m-\frac{m^2}{2t\psi^3}.
$$
Here $m/t$ extends continuously to zero. No derivative of $h'$ is available. Instead take the primitive of the first term using $s=s(u,T)$ defined by $Z(s,T)=u$:
$$
 \frac12\int_0^t \psi h'(Z)\,ds
 =\int_T^{Z(t,T)} h'(u)\,\frac{\psi(s(u,T),T)^2}{U(s(u,T),T)}\,du .
$$
The inverse is $C^1$, even at the initial endpoint since $Z_t$ is bounded away from zero. The integral on the right has a continuous $T$ derivative by the moving-endpoint rule and continuity of $h'$. For the remaining terms take difference quotients of the integral equation. The coefficient of the quotient of $m$ from the quadratic term involves $(m(t,T')+m(t,T))/t$, which extends continuously and converges uniformly. The other coefficient differences converge uniformly by the $C^1$ bounds, with $m^2/t=O(t)$. Subtracting the limiting linear integral equation and applying Gronwall gives a continuous derivative $m_T$.

Fix a short positive time $t_*$ and use $\theta=Z(t_*,T)$ as parameter. Then $dU(t_*,T)/d\theta=m(t_*,T)/t_*$ is $C^1$. Thus the initial data $Y=t_*$ and $H=-\psi/U$ at depth $\theta$ are $C^2$ in $\theta$. From there continue to any smaller fixed positive depth. The vector field for $(Y,H)$ is smooth in state and $C^1$ in depth, enough for two derivatives in the initial depth by the initial-time variation formula. The state derivative estimates following (13) continue these two derivatives down to zero. Consequently $(X,P_*(0))$ is a $C^2$ curve in $\theta$. At a regular value of $X$, the function $\Pi(X)=P_*(0)$ is $C^2$ on each local branch.

For clarity, the endpoint momentum has expansion
$$
 w^{-3}rp=J+\Pi+(L-g_0/16)/X^2+o(1)
$$
with one branch derivative. The remainder bounds in (12) now also hold for two branch derivatives. For the boundary anchor, $r_X(e)=1+I(e)/X^2+O(e^4(1+|\log e|))$. In the derivative of the area with $XJ+K/X$ subtracted, multiply the momentum by this factor. By $IJ\to g_0/8$ and $L+K=JB+c\to c-g_0/16$, $c=-J(1)B(1)$, the result tends in $C^1$ to $\Pi+c/X^2$. This proves existence and identifies the limiting derivatives on the regular unique minimizing branches. For a cutoff anchor the missing $IJ$ term changes the limit by $-g_0/(8X^2)$, the derivative of the extra term in (15). Both prescriptions give the same density after application of the radius operator.

### Regular radii and truncation of a boundary-anchored cap

Critical values of the $C^1$ function $X(T)$ have measure zero. At every regular value there are finitely many caps by compactness, locally given by regular branches. On each branch $A_{e,T}=w(e)^{-3}r(e)p(e) r_T(e)$ by the ordinary endpoint variation (the axis term vanishes). Thus the derivatives of the subtracted costs with anchor at zero converge locally on a regular branch. The derivatives of two branches of $W$ at a tie differ by $\Delta P$ by (12)–(14). More explicitly, $w^{-3}rp$ differs by $\Delta P+o(1)$, and the two $r_R(e)$ at fixed branch radius $X=R$ differ by $O(e^4(1+|\log e|))$. Crossings are therefore isolated locally among regular values.

Consequently almost everywhere a unique regular minimizing branch persists nearby. For the cutoff-anchored version, $r(e,T)\to X(T)$ in $C^1$ locally and (15) selects the same branch for small $e$. Differentiating its endpoint momentum at $r(e,T)=R$ yields convergence of the subtracted second derivative to that in (15). In detail, $Y(e)=R^2$ there and $L(e)+K(e)=J(e)B(e)+{\rm const}$ has a finite limit. The momentum expansion above after subtracting $J-K/R^2$ thus converges in $C^1$ by (13) and the implicit function theorem. By the preceding reparametrization, even for a $C^2$ interior wall, (12) on a regular branch with $X(T)=R$ also gives directly the same limit of the differential expression for the area truncated **after** anchoring at zero. In particular the density of the left side of (16) equals the limiting ordinary function almost everywhere. The singular part is nonpositive.

For completeness consider a radius where regularity or uniqueness might fail and derivatives are taken **after truncating** a chosen least cap anchored at zero. At a critical tip, $A_{e,T}\ne0$ for all sufficiently small $e$, by (14), the immersion property and the endpoint variation. Along any sequence of nearby selected tips tending to that tip the difference quotient of the area with respect to $X$ cannot then be finite. If the selected value is discontinuous there, differentiability already fails. Also, two distinct limiting least caps at a tie have truncated costs differing by $-e^2\Delta P/(8X)+o(e^2)$ by integrating (14) from zero, since their finite parts agree. Continuity for all small cutoffs precludes two such cluster tips. Compactness now leaves a single regular branch whenever these truncated derivatives exist for all small cutoffs. This reasoning also works along a common sequence of differentiable cutoffs tending to zero. The following pointwise check also avoids two derivatives with respect to the original tip parameter. In the variables $(X,P_*(0))$, $r(e)$ is smooth, with nonzero derivative in $P_*(0)$ by (14). The first derivative of the truncated area is the endpoint momentum times $d r(e)/dX$. If it is differentiable, this implies existence of the second derivative of $P_*(0)$ as a function of $X$ at that point. Its term in the area second derivative has coefficient $O(e^2)$. The remaining terms have the same limits by (12)–(13).

## 5. Identification of the UV coefficient

We verify the normalization without assuming convergence of the derivatives of a rescaled wall. For $\lambda\downarrow0$ use the rescaled wall $w_\lambda(z)=w(\lambda z)/\lambda$. It converges in $C^1$ on bounded intervals to $z/\ell_{\rm UV}$. The estimates (7), (11) and the value estimates (12) hold uniformly for these walls on compact intervals of positive anchor radii. For (12), integrate from a fixed small depth bounded away from the possible tips. The comparability constants of $w_\lambda$ are unchanged.

The finite part $S^{(\lambda)}(x)$ defined by (11) and (15) for the rescaled wall converges locally uniformly to the pure AdS finite part. Indeed for any converging sequence of such radii the tips have a convergent subsequence bounded away from zero. On each positive slab the capped profiles converge to the pure cap there. Near the tip use (5), with $|v|\le C r$, compactness and uniqueness of the limiting integral equation. Then continue using the regular equations. Near zero the remainder in (12) is uniform and $J_\lambda,I_\lambda,B_\lambda$ converge at each fixed positive depth by dominated convergence. Radius convergence down to zero follows from (7). In pure AdS there is exactly one regular cap over a given radius, by uniqueness from the tip and dilation. These arguments identify all subsequential limits.

Changing the reference depth of $K$ only adds a constant times $1/x$. Scaling the cost and (11) shows that $S^{(\lambda)}(x)$ is $\lambda S(\lambda x)$ modulo this mode. In pure AdS, $B=-z^2/8$ and $g=g_0$, so scaling the unit cap gives finite part
$$
                    \frac{\text{constant}-(g_0/8)\log x}{x}.
$$
Applying the differential operator gives $g_0/8$. Thus the distributions
$$
          \frac{x}{2}(D_x^2-1)[\lambda S(\lambda x)]
                 \ \longrightarrow\ g_0/8 .                             \tag{17}
$$
By (16) they are bounded above by $g_0/8$ and have nonpositive singular part. If the ordinary UV limit in the question were strictly smaller, their densities on $1<x<2$ would eventually be bounded almost everywhere by a strictly smaller constant, by the preceding regular-radius argument. Testing against a positive bump contradicts (17). A larger limit is excluded by (2) or (16). This argument identifies the limit when it exists as stipulated. It does not infer convergence of pointwise second derivatives from convergence of areas alone.

Finally restore $2\pi/(4G_5)$, obtaining (1). Only the specified Einstein area prescription and the stated endpoint and sign conditions on the wall enter the comparison.
