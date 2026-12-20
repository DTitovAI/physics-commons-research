# The pressure offset exists in the periodically closing wedge

Denis Titov · Independent researcher · PC-90466

## 1. Assertion and proof strategy

For the classical positive periodic solutions in [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/3671), the answer is **yes**. With the proposed $A$, the coefficient $\kappa$ of Zhang and Cui and a single finite real $D$,
$$
 \left(\frac{A}{2\sqrt\delta\,P_\delta}\right)^{2/3}
 =\log(1/\delta)-\kappa\log\log(1/\delta)+D+o(1).
$$
The argument gives existence, with no numerical estimate for $D$. It treats exactly the stipulated continuum problem.

We use the [proposers' mathematical note, version 717c8a03](https://github.com/DelicateNorman/tilted-gas-film/blob/717c8a03d85d419812468ffb5f01da31bbaa8448/proof.md), abbreviated ZC. Their barriers with different free constants already give a bounded remainder. Here is how to identify one constant.

* First pass to zero clearance **away** from contact, using uniqueness of the periodic outer limit.
* Rescale the remainder on closing space-time boxes. In the rescaled variables the unknown part has bounded ancient limits governed by the heat equation in dimension six.
* Along one subsequence these limits give the same constant on an initial slice and a lateral face. The endpoint of the slice at the wall requires an extra comparison.
* Use the data on just one sufficiently small box to trap the peak for **all** sufficiently small positive clearances. This last step rules out slow drift of the constant between scales.

## 2. Inputs and conventions

Put $d=\delta+1-\cos t$, $h=x+d$, $v=hp$, $w=v^2$, using subscripts $\delta$ only as needed. The equation and residual, with the super-solution sign nonpositive, are
$$
 2v_t=h w_{xx}-w_x,\qquad
 \mathcal R(w)=h w_{xx}-w_x-w_t/\sqrt w.
$$
The end values are $w=h^2$. We use the positive-part comparison of ZC §3, the bounds $v\ge x$, $w\le h^2+2x$ of §§3–4 and the following specific results of §§6–14. All comparisons below take place at positive clearance.

Let $a,A$ be as in the question, $b(0)=0$ and $b'=f$ with
$$
 f(s)=\frac83 s e^{a/s^3}\int_0^s t^{-5}e^{-a/t^3}(1-3t^2/2)\,dt,\qquad
 n(s)=1-s f(s)/2,\quad E=s\partial_s .
$$
Here $n$ is a profile function. We need
$$
  \frac32s^2(n-En/2)+3 f/A=1,\qquad
 f(s)=2/s+O(s^{-3})\quad(s\to\infty).                       \tag{1}
$$
In particular $b(s)-2\log s$ tends to a finite number $b_\infty$. Use ZC §8's bounded $b_1$ and $\kappa$. Explicitly $\kappa$ is the average of
$1-n-\frac32En+\frac32s^2(nEn+4n^2)$ with density proportional to $s^{-5}e^{-a/s^3}$, and $b_1$ is the primitive vanishing at zero of the function obtained from the integral formula for $f$ by replacing $1-3t^2/2$ by $\kappa$ minus that integrand being averaged.

For a fixed real $\ell$ write $W_\rho^\ell(x,\tau)=A^2 x y^{-3}$ with
$$
 y+\kappa\log y+b(s)+b_1(s)/y+\rho y^{-1/2}=\ell-\log x,\qquad
 s=\tau/\sqrt{xy},\qquad \rho=\pm1.                            \tag{2}
$$
Take the large root, and set $W=0$ at $x=0$. We record exactly the freedom in this comparison.

1. Fix **any** real $\ell$. In a sufficiently small neighborhood of the contact point in $(x,t,\delta)$, the lower trial is $W_+^\ell(x,-t)$ for $t\le0$ and the upper one is $h^2+W_-^\ell(x,\sqrt{2d})$ on either side of zero. Here it is the neighborhood that can depend on $\ell$. These are differential inequalities, without boundary ordering yet. Indeed, ZC §§9–11 give $y\asymp \log(e^\ell/(x+\tau^2))$, $W_\tau\ge0$, $W_{xx}>0$, $x s^2 W_{xx}=O(A^2 y^{-4})$ and ideal residual of sign $\rho$ with magnitude at least $A^2/(4y^{9/2})$. For the lower trial $h\ge x+t^2/2-t^4/24$ costs at most $O(A^2t^2 y^{-3})$. For the upper trial $|(\sqrt{2d})'|\le1$ and adding $h^2$ costs at most $2|d'|$. For fixed $\ell$ these errors are negligible, uniformly as $x+t^2+\delta\to0$ (use $|d'|\le\sqrt{2d}$ for the upper). This justifies using later a different aspect ratio from ZC.
2. For **some** fixed $\ell_l,\ell_u$ the lower and upper trials respectively bound the actual $w_\delta$ in a fixed small closing rectangle for all sufficiently small $\delta$ (ZC §§12–13). The upper bound also continues across zero. ZC §14 gives $x_\delta/\delta\to1$, $t_\delta/\sqrt\delta\to0$ at any space-time maximizer. In brief, the lower comparison at $(\delta,0)$ gives a peak of at least order $\delta^{-1/2}\log^{-3/2}(1/\delta)$. The upper comparison first gives $x+d=O(\delta\log^3(1/\delta))$ there, then $y\ge\log(1/\delta)-O(\log\log(1/\delta))$, forcing $4\delta x/(x+d)^2\to1$.

The new argument starts with these inputs. In particular we do not assume any matching of $\ell_l,\ell_u$.

## 3. The periodic outer limit

We give details of the interior compactness used twice below. On a bounded cylinder in one space variable suppose $q$ is bounded and solves
$q_t=\alpha q_{xx}+\beta_0 q_x+\gamma_0$ with bounded coefficients and $\alpha$ bounded below by a positive constant. For a nonnegative smooth spatial cutoff $\phi\le1$ of compact support, put $I=\int\phi^4 q_x^2$, $J=\int\phi^4 q_{xx}^2$. Integration by parts with multiplier $-(\phi^4 q_x)_x$ and Young's inequality give
$$
 I'+cJ\le C(1+\int\phi^2 q_x^2),\qquad
 \int\phi^2 q_x^2\le C(1+\sqrt J).
$$
The latter follows by integrating against $q$ and absorbing the mixed cutoff term. Thus $I'+c'J\le C'$ and $I'\le C''-c''I^2$. This bounds $I$ after any fixed time from the bottom, independently of the initial derivative. It then bounds the interior space-time integrals of $q_{xx}^2,q_t^2$. Spatial Cauchy-Schwarz gives exponent $1/2$ and averaging over a spatial length $\sqrt{|\Delta t|}$ gives time exponent $1/4$. To justify the derivative identity with just classical regularity, smooth in time on compact subintervals in the integration-by-parts identity, then pass to the limit in the products of the continuous derivatives. The estimates include the top face. They require no coefficient derivative bounds.

By $v\ge x$ this applies to $w_\delta$ on positive interior spatial compacts across the entire time circle. Every sequence has a locally uniform subsequential limit. These limits extend continuously to the same boundary values. Here are explicit bounds ensuring this.

* At zero use the upper bound $h^2+2x$. Near a time with $1-\cos t>0$ take a preceding time interval with $d\ge c>0$. Let $q(t)$ rise from zero to $d(t)$ by multiplying $d$ by a smooth cutoff in $[0,1]$ equal to one near the time in question. Then $(q(t)-Kx)_+$ is a lower mass trial for $K$ large, since on its positive set the spatial right side is $2hK^2+2K(q-Kx)\ge2cK^2$. At contact the upper bound alone suffices.
* At one, on $x\ge1/2$, the periodic lower mass trial $(h-K(1-x))_+$ works for large $K$ by $2h(1+K)^2-2(h-K(1-x))(1+K)\ge2hK(1+K)$ where positive. The upper squared-mass trial $h^2+C(1-e^{-4(1-x)})$ has spatial excess $4C e^{-4(1-x)}(1-4h)$, sufficient to dominate $2|d'|$ and to match at $1/2$ for large $C$. For the lower trial one can apply the mass inequality distributionally, since its square has zero derivative at the advancing zero.

For any two limits $v_1,v_2$ write $z=(v_1-v_2)_+$, $B=(v_1+v_2)/2$, $h_0=x+1-\cos t$. On the open spatial interval
$$
 z_t\le h_0(Bz)_{xx}-(Bz)_x
$$
in distributions. Indeed apply the positive-part inequality to the smooth approximating pair, using the sign of the difference of squares. The additional term is bounded in absolute value by $|\delta_1-\delta_2|\,|(w_{\delta_2})_{xx}|/2$, tending to zero locally in $L^1$ by the interior estimate. Pass to the limit, with no differentiation of the limiting positive part needed.

Integrate over a period against the tent $\psi$ linear from $(0,0)$ to $(\epsilon,1)$ to $(1,0)$. This gives
$$
 0\le \iint Bz\,(h_0\psi''+3\psi').
$$
For fixed $\epsilon$ first cut the tent off at the endpoints and smooth its corner. Endpoint errors vanish: $\psi$ vanishes linearly, $Bz$ tends uniformly to zero there and the integrated absolute second derivative of the cutoff modification is bounded for fixed $\epsilon$. The corner curvature contributes a nonpositive measure. Thus
$$
 \frac1{1-\epsilon}\int\!\!\int_\epsilon^1 Bz\,dx\,dt
 \le \frac1\epsilon\int\!\!\int_0^\epsilon Bz\,dx\,dt\ \longrightarrow\ 0.
$$
It follows that $v_1\le v_2$ since $B>0$ in the interior. Exchanging $v_1,v_2$ proves uniqueness. Denote by $w_0$ the resulting locally uniform limit of the entire family. Only positive-$x$ compact convergence will be used.

## 4. The rescaled remainder

For small $r>0$ write $l=\log(1/r)$, $H=l-\kappa\log l$, $x=rX$, $t=\sqrt{rH}\,u$ with $u\le0$. Put
$$
 U_{r,\delta}(X,u)=H\left(\frac{H^3 w_\delta(x,t)}{A^2 x}-1\right),
 \qquad P(X,u)=3\log X+3b(-u/\sqrt X).                        \tag{3}
$$
For $u<0$, $P(0,u)=6\log(-u)+3b_\infty$ by continuity. On compact subsets of $X>0,u\le0$ the same normalization applied to either trial $W$ in (2), at $\delta=0$, gives
$$
                 P(X,u)-3\ell+o(1).                           \tag{4}
$$
This also holds uniformly down to $X=0$ in the sense of a right limit on $0<X\le C$ when $u$ stays in a compact negative interval. In fact substitute
$y=H+\ell-\log X-b(-u/\sqrt X)$ in (2). Its correction to $H$ is bounded in either region, $\log H-\log l=o(1)$ and $s b'(s)$ is bounded. Replacing $\sqrt H$ by $\sqrt y$ in $s$ therefore changes $b$ by $o(1)$. For the upper trial also use $\sqrt{2(1-\cos t)}=|t|(1+O(t^2))$. The derivative of the left side with respect to $y$ is $1+O(1/y)$ by ZC §9, so the root error is $o(1)$. Expansion of the inverse cube proves (4). Uniformity holds also for $\delta=o(rH)$ in the upper trial on compact negative time intervals, and on positive-$X$ compacts through $u=0$ by bounded $b'$. The term $h^2$ contributes $o(1)$ on positive-$X$ compacts under this smallness assumption.

Consequently $U_{r,0}-P$ is locally bounded, with limiting bounds $-3\ell_l,-3\ell_u$ independent of the compact set. We now prove that on some sequence $r_j\downarrow0$
$$
                  U_{r_j,0}\longrightarrow P+C               \tag{5}
$$
locally uniformly through the top face, with **one** real constant $C$ for the whole half-plane.

One may work with positive clearances throughout the compactness proof. Start with any $r_j\downarrow0$. By Section 3 choose $\delta_j\le r_j^2$ so small that $U_{r_j,\delta_j}-U_{r_j,0}$ tends to zero uniformly on each compact of an increasing exhaustion, by diagonal selection. Write $U=U_{r_j,\delta_j}$, $R=1+U/H$, $D_0=X/H+d/(rH)$. The exact equation is
$$
 U_u=\frac{A\sqrt R}{\sqrt X}
       [D_0(XU_{XX}+2U_X)-R-XU_X/H].                           \tag{6}
$$
Set $Z=U-P$. By (1),
$$
 P_u=\frac A{\sqrt X}\,[\tfrac{u^2}{2}(XP_{XX}+2P_X)-1]
$$
since $XP_{XX}+2P_X=3(n-En/2)/X$. On each positive-$X$ compact through $u=0$, $D_0=u^2/2+O(1/H)$ and $R=1+O(1/H)$. Subtracting gives
$$
 Z_u=A\sqrt{R/X}\,[D_0 X Z_{XX}+(2D_0-X/H)Z_X]+O(1/H).
$$
The error uses only bounded derivatives of $P$ there. In time $\theta=u^3/3+u/H$ this is uniformly parabolic with bounded drift and forcing, since $D_0\asymp u^2+1/H$. The estimate of Section 3 on slightly larger cylinders proves local compactness also in $u$, including $u=0$. The varying time transformations converge uniformly on bounded intervals and the bottom can be kept a fixed distance away in $\theta$.

For $u<0$ the derivative bounds on interior compact sets permit passing to weak $L^2$ limits of the derivatives against uniformly convergent coefficients in (6). A subsequential limit $Z_*$ is bounded on the entire half-plane by (4) and the fixed barriers, and satisfies
$$
 (Z_*)_u=\frac{A u^2}{2}\sqrt X\,(X(Z_*)_{XX}+2(Z_*)_X).
$$
Let $X=|y|^4$ in $\mathbb R^6$ and $\sigma=A u^3/96$. Then $\Delta_y=16\sqrt X(X\partial_{XX}+2\partial_X)$ on these radial functions. The transformed equation is the heat equation off the origin for $-\infty<\sigma<0$. The origin is removable distributionally: cutting a test function off on a ball of radius $\eta$ costs at most $O(\eta^{6-2})$ by boundedness. Every bounded ancient solution on all of space is constant. For example mollify in space-time away from the top, represent the smooth bounded solution by the heat kernel from time $S$ earlier, and bound each spatial derivative by $O(S^{-1/2})$. Let $S$ grow, then remove the mollifier. The equation fixes the time dependence as well. Continuity gives the same value at the top. This proves (5), so far without comparing different subsequences.

## 5. Closing the end of the initial face

We need a one-sided estimate up to the wall, where (3) at positive clearance has a singular contribution from the end data. Define $U^-=U_{r,\delta}$ and let $U^+$ use $w_\delta-h^2$ in (3). We prove at $u=-1$ that for each $\eta>0$, for all sufficiently large $j$ and then all sufficiently small $\delta>0$ depending on $j$,
$$
 U^-\ge P+C-\eta,\qquad U^+\le P+C+\eta
                 \quad(0<X\le1,\ r=r_j).                    \tag{7}
$$
For $X$ bounded away from zero this follows from (5) and Section 3. By the old lower and upper comparisons and (4), we have uniformly $U^-\ge -K$ and $U^+\le K$ on $0<X\le1$, $-2\le u\le-1$ for a fixed $K$ (impose $\delta\le r^2$ throughout). This is precisely why two normalizations are used.

Set $M=P(0,-1)+C$. First choose $0<\sigma<1$ small, then $\epsilon>0$ small, so that
$|P(X,u)+C-M|<\eta/8$ for $0\le X\le\epsilon$, $-1-\sigma\le u\le-1$. At $X=\epsilon$ equation (5) and then Section 3 give $|U^--M|<\eta/4$ on this interval. For $0<X\le\epsilon$ put
$$
 B(u)=B_0 e^{-(u+1+\sigma)/\sqrt\epsilon},\qquad
 F_\pm=M\pm[\eta/3+B(u)(1-X/(2\epsilon))+6(\epsilon-X)] .
$$
Here $B_0>2(K+|M|+1)$ is fixed. Use lower squared mass $A^2x H^{-3}(1+F_-/H)$ and upper squared mass $h^2+A^2x H^{-3}(1+F_+/H)$. They are ordered at the bottom, right and left sides by the bounds just given, with continuity in the squared masses at zero.

For the sign test write $R_F=1+F/H$. Without $h^2$ the exact residual divided by $A^2H^{-3}$ is
$$
 D_0(XF_{XX}+2F_X)-R_F-X F_X/H
       -\sqrt X\,F_u/(A\sqrt{R_F}).                         \tag{8}
$$
For the upper trial the time term involving $F_u$ is reduced in absolute value and the extra term is at most $2|d'| H^3/A^2=o(1)$, uniformly on this strip. For large $j$, $D_0\ge1/3$ and $1/2<R_F<2$. The first term has sign $\mp$ and magnitude at least $(B/\epsilon+12)/3$. The last term has magnitude at most $\sqrt2 B/A$ and $|X F_X/H|\le(B_0/2+6\epsilon)/H$. Thus for sufficiently small fixed $\epsilon$ and large $j$ the residuals have the required signs for **all** $0<X\le\epsilon$. This estimate does not use differentiability of the limiting outer solution at the contact point.

Apply comparison. At $u=-1$ we can make $B_0 e^{-\sigma/\sqrt\epsilon}+6\epsilon<\eta/3$ in the initial choice of $\epsilon$. This proves (7) on the small end, and on $[\epsilon,1]$ compact convergence supplies the rest. The transient is needed only at the bottom of this strip. Its decay exponent is chosen so that its time derivative in (8) remains of order $B$ right up to $X=\epsilon$, whereas the spatial term is of order $B/\epsilon$. In particular the order of choices is $\eta,\sigma,\epsilon,j,\delta$.

## 6. One matching box controls the entire remaining tail

Fix $a_0>0$ and take
$$
 \ell_l'=-C/3+a_0,\qquad \ell_u'=-C/3-a_0 .
$$
At $u=-1$ and $0<X\le1$, (4) puts the normalized lower trial near $P+C-3a_0$ and the upper trial after subtracting $h^2$ near $P+C+3a_0$. Thus (7) with $\eta=a_0$ gives the ordering at the initial time. At $X=1$, $-1\le u\le0$, the same conclusion follows from (4), (5) and Section 3. Choose one sufficiently large $j$ and **fix it**. All these inequalities hold for every sufficiently small positive clearance. On this shrinking family of boxes the differential signs hold by Section 2 because $rH\to0$ as $j\to\infty$ and the two parameters are fixed.

At the upper right corner $x=r,t=0$ there is strict upper slack, bounded below for this fixed $j$ in the limit $\delta\downarrow0$. By Section 3 and continuity of the trial at that positive $x$, the upper side ordering at $x=r$ continues to a fixed small positive time (allowed to depend on $j$), still inside the sign region. At $x=0$ the lower trial is zero and the upper trial equals the boundary value. Hence
$$
 W_+^{\ell_l'}(x,-t)\le w_\delta(x,t)
 \quad(-\sqrt{rH}\le t\le0),\qquad
 w_\delta(x,t)\le h^2+W_-^{\ell_u'}(x,\sqrt{2d})
$$
on $0\le x\le r$, with the upper comparison from $-\sqrt{rH}$ through that positive time. Comparison on closed rectangles only needs the indicated signs in the open spatial interval. For example compare with the smooth positive exact solution and linearize the square root against its bounded derivatives for each fixed $\delta$.

Let $L=\log(1/\delta)$ and $T=L-\kappa\log L$. At $(\delta,0)$ the lower root in (2) is $T+\ell_l'+o(1)$ since $b(0)=0$. The lower pressure bound therefore gives $Y_\delta\le T+\ell_l'+o(1)$. Every global maximizer is within the upper comparison box for small $\delta$ by Section 2. There $x/\delta\to1$, $d/\delta\to1$, $\sqrt{2d/(xy)}\to0$, so the upper root is $T+\ell_u'+o(1)$. In
$$
 P_\delta^2\le 1+A^2 x(x+d)^{-2}y^{-3}\le1+\frac{A^2}{4\delta}y^{-3}
$$
the additive one changes the resulting lower bound on $Y_\delta$ by $O(\delta L^4)$. Consequently
$$
 -C/3-a_0\le\liminf_{\delta\downarrow0}(Y_\delta-T)
 \le\limsup_{\delta\downarrow0}(Y_\delta-T)\le-C/3+a_0 .
$$
Letting $a_0$ decrease to zero proves the claim with $D=-C/3$. Although $C$ first arose from a subsequence of auxiliary spatial scales, the final inequalities constrain every small clearance. In particular any other choice of subsequence giving (5) has the same constant.
