# The displacement of the exact two-colour bilayer threshold

Denis Titov · PC-91447

I use the normalization of [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/14109).
Write ZC for X. Zhang and Z. Cui, [When do two layers cease to suffice?](https://github.com/DelicateNorman/detuned-bilayer-mirror/blob/d49e464764258aa5fc377407978ce124f2255197/proof.pdf).
Their §§2–6 supply the leading optimization, the angular variables, the upper contour and the strict gap on compact sets above $d_*$. Here I obtain a first correction to the contour and control the two places per revolution where the forward speed vanishes. In particular the comparison on the equality side is exact at nonzero contrast.

## 1. Answer by finite quadratures

Keep $A,\beta,g,d_*$ as in the question. Put $C=A\cos\beta$, $e_0=-d/3$, $l=\pi d/6$ and

$$
 D_1=\frac{(3/2)\pi C^2 l}{1+8l^2/3},\qquad w_1=(d+8D_1/3)/9,\qquad
 C_1=\frac{d}{18\cos\beta}-\frac{d e_0\tan\beta}{3}-Ce_0 .
$$

Here and below $d$ is in a small closed neighborhood of $d_*$ inside $(0,1/2)$.
Parametrize a circle of length $2\pi$ by

$$
 z=s-3g(s)+3\beta,\quad p(z)=\tfrac16\tan(g(s)-\beta),
 \qquad 0\le s\le 2\pi
$$

extending $g$ with period $\pi$. Exclude $s=0\bmod\pi$ when taking derivatives. Let $t_0=\pi/2$, $t_1=t_0+2\pi$, $k=2+hd$ and $u=u(t)\in\{-1,1\}$. The following formulas define ordinary one-dimensional quadratures. In them $Y=2t+z$, $a=\cosh h-u\sinh h\sin t$, $a_2=\cosh h-u\sinh h\sin Y$. Use removable values at $h=0$. With $w=2/3+hw_1$, $c=C+hC_1$ put

$$
 f_h=\frac{k a_2/a-2}{h},\quad
 j_h=\frac{u(\sinh h/h)[w\cos t+(1-w)k\cos Y]-c}{2a}.
$$

Use the sign

$$
 u_z(t)=\operatorname{sgn}\{\tfrac23(\cos t+\cos Y)+4p(z)(\sin t-\sin Y)\}.
$$

In all derivatives of integrands hold the sign and the scalar multiplier $p=p(z)$ fixed. Put

$$
 V(t)=\int_{t_0}^t f_0\,dt,\quad v=V(t_1)/\pi,\qquad
 M=\frac1\pi\int_{t_0}^{t_1}
 [(\partial_h+V(t)\partial_z)(j_h+p f_h)]_{h=0}\,dt ,
$$

where every integrand uses $u_z$. Define

$$
 P_1(z)=-M/v-(\pi/2)p'(z)v,\qquad
 I_1(d)=\int_{0}^{2\pi}P_1(z)\,dz,\qquad
 I_0(d)=\frac13\int_0^\pi \tan(g(s)-\beta)\,ds .
$$

**The limit asked for exists and equals**

$$
 \boxed{\displaystyle\frac{3 I_1(d_*)}{\beta'(d_*)\int_0^\pi\sec^2(g(s)-\beta(d_*))\,ds}}. \tag{1}
$$

In particular the formula uses only elementary functions, integrals and the root given in the question. The integrals at the joins converge. Numerical quadrature suggests approximately $1.12734$ for (1). The accompanying computation is optional and gives no certified decimal enclosure.

## 2. The supporting weight and a test at the middle of the long layer

Write $P=a_0+b_0$ for the physical cell length, with short positive layer $a_0=P/2-X$ and long negative layer $b_0=P/2+X$. Let $U=(P-\pi)/2$, $W=(kP-2\pi)/2$. The positive log spectral radii $m_j$ near the optimum obey (ZC §7)

$$
 \sinh^2(m_1/2)=\sinh^2h\cos^2 X-\cosh^2h\sin^2 U,\quad
 \sinh^2(m_2/2)=\sinh^2h\sin^2(kX)-\cosh^2h\sin^2 W.
 \tag{2}
$$

Interchanging signs or cyclically moving the origin of a period gives the same rates. In coordinates $X,e=(P-\pi)/(\pi h)$, the rates $m_j/(Ph)$ extend analytically from the right near $(\pi/6,e_0,0)$. At zero they are the lengths in ZC §2 projected onto the horizontal axis,

$$
 \sqrt{(2\cos X/\pi)^2-e^2},\quad
 \sqrt{(2\sin(2X)/\pi)^2-(2e+d)^2}.
$$

The leading minimum has its unique maximum here when the short layer comes first. Indeed the weighted triangle inequality of ZC requires equality in $2\cos X+\sin(2X)\le3\sqrt3/2$ and alignment of the two vectors. The same localization applies to all maximizing sequences as $h\downarrow0$ by the period bounds of ZC §2. The gradients are nonzero and opposite in ratio $1:2$, with supporting weights $2/3,1/3$. The Hessian of the weighted average is negative definite. This follows by differentiating $\sqrt{r^2-t^2}$, whose Hessian is negative semidefinite with kernel the radial direction, and using strict concavity in $X$ of both radii there.

The equations of equal rates and stationarity of their weighted average in both variables thus have invertible linearization in $(X,e,w)$ (the bordered Hessian with nonzero border). They give the true optimum for small $h$ by local strict concavity with the adjusted weight and localization. In particular $m_1=m_2=m=PB$, $w=w(h,d)$ and $c=B/h$ are smooth, with $w,c$ taking the values and first derivatives used in §1. Here are details of those derivatives. For $r=(1-w)k/w$, stationarity gives

$$
 r=\frac{\sin(2X)}{\sin(2kX)},\qquad
 \sin(2U)+r\sin(2W)=-\frac{B\sinh m}{w\cosh^2 h}.
$$

Set $D=\cos^2 X-\sin^2(kX)=\coth^2 h(\sin^2 U-\sin^2 W)$. Write $D=hD_1+O(h^2)$. Then $r=1-4hD_1/3+O(h^2)$, $W=-U+O(h^2)=lh+O(h^2)$ and

$$
 (U+W)/h^2=-3\pi C^2/4+4l D_1/3+O(h).
$$

Substitution gives $D_1$ and $w_1$ in §1. Differentiating the weighted rates at fixed $X,e$ suffices for $c'$ by stationarity and balance. Only the second numerator contributes at first order, from $(kX)'=d\pi/6$ and $(W/h)'=\pi d e_0/2$, yielding $C_1$.

Replace an infinitesimal portion at the centre of the long layer by the opposite material at fixed period. The derivative, per length replaced, of the weighted **sum of log multipliers** is

$$
 (\cosh(2h)-1)B+
 \frac{w\sinh^2(2h)}{\sinh m}\big[-\sin a_0+r\sin(k a_0)\big].\tag{3}
$$

Indeed in coordinates making the long material a rotation with generator $k_j J$, the short generator is $k_j(\cosh(2h)J\pm\sinh(2h)K)$, $J^2=-I,K^2=I,JK=-KJ$. In the half trace the $J$ term gives $(\cosh(2h)-1)$ times the long-length derivative and the other term gives $k_j\sinh^2(2h)\sin(k_j a_0)$, since the two half rotations cancel across $K$. The log derivative multiplies by $-1/\sinh m,+1/\sinh m$ respectively. Stationarity in the long length gives (3).
The bracket equals

$$
 \cos X(\sin X/\cos(kX)-1)+O(h^2)=-\sqrt3\, D_1h+O(h^2)
$$

because the two angular shifts contribute $-U\sin X-rW\cos(kX)=O(h^2)$. Thus (3) is strictly negative of order $h^2$, uniformly. Dropping this term at a double zero would lose the exact comparison.
## 3. An exact turn inequality

Use ZC's vector phases $t=2\theta_1-\pi/2$, $Y=2\theta_2-\pi/2$, $z=Y-2t$ and log lengths $r_j$ of the two evolving unit inputs. Then $dt/dL=2a>0$. Hence a turn can use any piecewise constant sign in $t$. From now on $w,c$ are the **exact** weight and $B/h$. The equations are

$$
 dz/dt=h f_h,\qquad d(w r_1+(1-w)r_2-BL)/dt=h j_h.
$$

Starting at $z$ define $v_h=\Delta z/(\pi h)$, $J_h=(\int j_h\,dt)/\pi$ along that turn and
$L_h(z,p_*,u)=J_h+p_*v_h$. These quantities are uniformly bounded for bounded slopes. For a periodic slope $P_*(z)$ the exact test is

$$
 {\cal L}=J_h+\frac{1}{\pi h}\int_z^{z+\pi h v_h}P_*(y)\,dy.\tag{4}
$$

If the slope has integral zero and (4) is nonpositive for every turn, then $G=B$. Sum over full turns, retaining bounded end pieces and the bounded periodic primitive. The initial vectors may independently realize the two operator norms for the entire stack, and $\log\cosh(\log\|M\|)$ differs from $\log\|M\|$ by at most $\log 2$. Repetition gives the other inequality.

If the slope has negative integral and at each $z$ some finite sign profile has (4) nonnegative with $v_h$ bounded below by a positive constant for fixed $h$, then $G>B$. Follow these turns for arbitrarily many phase revolutions. The weighted excess per length is bounded below by a positive constant asymptotically, since turn lengths are bounded, and the periodic oscillation of a primitive after subtraction of its mean slope is bounded. A subsequence of the two norm rates has a limit $Q$ with $wQ_1+(1-w)Q_2>B$.

For clarity, convex combinations with a stationary bilayer rate can be achieved from below. Join any two long finite stacks by a homogeneous layer of length in a fixed bounded interval so that at both colours the leading output singular vector of the first has, after that layer, absolute projection at least $\gamma>0$ on the leading input vector of the second. Each projection is a sinusoid with amplitude bounded below by invertibility of the coordinate change to rotations. On $[0,2\pi]$ the union of the two bad sets has length $O(\gamma)$, uniformly in the vectors. Thus the log norm cost of a join is bounded. Choose the number of bilayers to obtain any prescribed limiting length fraction. A small fraction $\epsilon$ of $Q$ can be balanced by moving the bilayer $X$ by $O_h(\epsilon)$ at fixed $P$, since the difference of the two rates has nonzero derivative. By stationarity the balanced common rate is $B+\epsilon(wQ_1+(1-w)Q_2-B)+O_h(\epsilon^2)$. This proves strict improvement.

At $h=0$ the maximum of $L_0$ is

$$
 H(z,p_*)=2dp_*-C+
 \left\langle\left|\tfrac23(\cos t+\cos Y)+4p_*(\sin t-\sin Y)\right|\right\rangle ,
$$

with $Y=2t+z$ and brackets denoting a full-turn average. ZC §§3–5 give, for $\alpha=\arctan(6p_*)$,

$$
 H=A\,\frac{\cos g(z+3\alpha)-\cos(\alpha+\beta)}{\cos\alpha}.
$$

Thus $H(z,p(z))=0$, $\int p=I_0$ and $v=\partial_{p_*}H(z,p(z))>0$ except at $z_i^0=3\beta+i\pi$ ($i=0,1$). There the slope is $p_0=-\tan\beta/6$. The maximizing sign there has two simple switches and one double zero with no switch. For $i=0$ it is positive on $|t+\beta|<\pi/3$ modulo $2\pi$. For $i=1$ shift by $\pi$ and reverse the sign. The chosen section avoids all these zeros.

Here and subsequently constants can be chosen uniformly in the indicated neighborhood of $d_*$. Let $x$ be signed distance from a join, $a'=|x|$, and write $q(x)=p(z_i^0+x)-p_0$. Directly from $g'(s)=\cos((\pi+s)/3)/\sqrt{3-\sin^2((\pi+s)/3)}$ on $(0,\pi)$, $g'(0+)=1/3$, $g'(\pi-)=-1/3$, and $g''$ has strictly negative one-sided values at both ends. Consequently

$$
 v\asymp a',\quad
 q(x)\asymp b(x),\quad |q'(x)|=O(b(x)/a'),\qquad
 b(x)=\begin{cases}\sqrt{x}&x>0,\\ |x|&x<0.\end{cases} \tag{5}
$$

Indeed $v=6A\cos\alpha\sin g\,(1-3g')$ on the upper contour. The maximizing sign changes in $L^1$ by $O(b(x))$ from the join, by the four root formulas in ZC §4 or by factoring the sum of cosines after the angular shift. The function $H$ is $C^2$ with locally Lipschitz second derivatives there, since $\cos g$ has matching derivatives through order two. At the join $H_{p_*p_*}=0$, also seen by the expansion $g(s)=|s|/3+O(s^2)$.

## 4. Estimates at the joining phases

The following details control the loss of uniformity in a first-order expansion. For each optimum in §2 follow its expanding eigenlines, once with each material assignment. Over one period the two vector phases advance by $\pi,2\pi$ in $\theta_1,\theta_2$, by continuity from zero contrast. On the section they give fixed points $z_i^h=z_i^0+O(h)$ and profiles $u_i^h$. They are smooth in $h$ (for a profile this refers to the two switch locations). Indeed the signed monodromies minus identity divided by $h$ have two distinct limiting eigenvalues $\pm\pi C$. At $h=0$ the centres in $t,Y$ for the short positive layer are $-\beta,\beta$ modulo $2\pi$. To see this, integrate the phase equations over the physical period. At leading order the means of $u\sin t,u\sin Y$ are $e_0,(2e_0+d)/2$ respectively, with positive cosine means from expansion of the lengths. For short-layer centres $t_c,Y_c$ those sine means are $A\sin t_c,(A/2)\sin Y_c$. Reversing materials shifts both phases by $\pi$.

At fixed profile $\partial_z v_h=-2C+O(h)$ there. Set

$$
 p_i^h=-\partial_z J_h/\partial_z v_h=p_0+O(h)
$$

there, so $L_h$ and its $z$ derivative vanish at the fixed point. For a slope $p_i^h+q$ and input $z_i^h+x$, the fixed-profile cost is

$$
 (-2C+O(h))xq+O(x^2(1+|q|)). \tag{6}
$$

Here are useful uniform variation estimates. A first variation of $J_h,p_*v_h$ in the control is represented by integration against a bounded kernel. The Taylor remainder about any binary profile for these functionals or $v_h$ is $O(h\|u-\tilde u\|_1^2)$ for bounded $p_*$. For this purpose extend the two right hand sides by affine interpolation of their two sign values. In the integral equation for the phase the first variation solves the scalar linearized equation with forcing $h(f_+-f_-)\delta u/2$, hence is $O(h\|\delta u\|_1)$. The second is $O(h^2\|\delta u\|_1^2)$ by substitution, giving the stated bounds. Similarly the kernel at the end of a turn is obtained by propagating that forcing with the scalar fundamental solution and adding the direct integrand variation. It differs from its $h=0$ value by $O(h)$ uniformly, including under $O(h)$ changes of phase or slope. It is Lipschitz in $t$ with derivative on each layer differing by $O(h)$ from the leading derivative, since the running phase derivative and the changes of the propagation factor are $O(h)$. On a fixed interior subinterval of a layer the kernel depends smoothly on $h$ for the stationary family. All estimates also follow by differentiating finite-interval integrals with uniformly bounded coefficients.

For $L_h$ at $(z_i^h,p_i^h,u_i^h)$ the switch kernel vanishes at both actual switches and has the correct simple signs. Indeed a displaced switch changes the periodic profile, for which the starting relative phase can be adjusted by the implicit function theorem using $\partial_z v_h\ne0$. Its change has zero first variation in $L_h$. On this periodic trajectory $L_h$ is exactly the weighted excess divided by $\pi h$, and the two physical lengths are stationary for that excess. The leading zeros are simple there, giving the signs and uniform linear loss by the derivative bound. The same argument for an interior insertion identifies the variation with (3) times a positive conversion factor of order $1/h$ at the long-layer centre. Motion of existing physical boundaries has zero first variation. The leading kernel penalizes changes quadratically in distance to the double point. By smoothness in its neighborhood and (3), the loss per unit changed control there is at least $c_0(h+\text{distance}^2)$ for a constant $c_0>0$. The $O(h)$ drift of the centre does not affect the estimate. Away from these neighborhoods there is a fixed strict loss.
To quantify this, let $E_s$ integrate the absolute control difference from $u_i^h$ against distance to the nearest actual simple switch, off a fixed small double-point neighborhood. Let $E_b$ integrate it against squared distance to the double point inside that neighborhood, where the difference has mass $m_b$. Use disjoint fixed neighborhoods throughout. Bounded amplitude gives masses $O(\sqrt{E_s})$ and $m_b=O(E_b^{1/3})$ by splitting at a distance threshold. Put $E=E_s+E_b$. The stationary cost loses at least a fixed multiple of $E+h m_b$ after absorbing $O(h\|u-u_i^h\|_1^2)$, first for small mass and then by the $E$ term for larger mass. The leading velocity kernel is proportional to $\sin t-\sin(2t+z_i^0)$, vanishing at all three zeros. Hence

$$
 |v_h(z_i^h+x,u)|\lesssim a'+E_s+E_b^{2/3}+h m_b+h\sqrt{E_s}. \tag{7}
$$

Here Cauchy–Schwarz gives $\sqrt{E_b m_b}\lesssim E_b^{2/3}$. Moving $z$ by $x$ changes the cost difference from the fixed profile by at most a constant times $a'\|u-u_i^h\|_1$. Equations (6), (7) and the loss bound prove that for some fixed large $N$, the straight slope $p_i^h+Nx$ gives

$$
 L_h\le -c_2(x^2+E+h m_b) \tag{8}
$$

in a fixed small neighborhood. To justify the absorption, the estimate for the double neighborhood in moving $z$ is
$O(a' (E_b^{2/3}+h m_b)+x^2m_b)$.
Indeed the leading cost kernel's phase derivative at the double zero vanishes by the cosine factorization (both factors vanish). The derivative of the kernel changes by $O(h)$, uniformly also on the intermediate profiles, by the variation equations. This proves the sharper estimate. The simple-switch error $O(a'\sqrt{E_s})$ costs a fixed multiple of $x^2$ after absorption. Terms from $Nx$ times the velocity difference cost $O_N(|x|^3+h^2 x^2)$ after absorption, with $O(N a' E_s)$ and $O(N a'h m_b)$ absorbed directly. Taking $N$ large before shrinking the neighborhood gives (8).

We next give slopes on $Rh\le a'\le \rho$, with $R$ sufficiently large and $\rho$ sufficiently small. Write

$$
 T(x)=\begin{cases}h/\sqrt{x}&x>0,\\h&x<0.\end{cases}
$$

For some fixed $K$, the slopes

$$
 p_i^h+q(x)\mp K T(x) \tag{9}
$$

give respectively a nonpositive test for all profiles, and a positive test for a forward profile. The following bounds include enough margin to use interpolated slopes later.

For the minus sign, $H(z_i^0+x,p_0+q(x)-KT(x))\le -c_3 K a' T(x)$. In fact $H_{p_*}\asymp a'$ at the upper root and $H_{p_*p_*}=O(b(x))$ throughout this displacement by (5) and Lipschitz continuity. Take $R$ large after $K$, so $K T(x)/b(x)\le K/R$. For any profile compare $L_h$ at (9) to $L_0$ at the corresponding leading slope. At $u_i^0$ the difference is $O(h(a'+b(x))+h^2)$ by smooth dependence and stationarity at $x=q=0$ (changing the two switch positions by $O(h)$ costs $O(h^2)$). For changes off that profile the additional error is bounded above by

$$
 C h\|u-u_i^0\|_{1,\mathrm{off}}-c_4 h\|u-u_i^0\|_{1,\mathrm{double}}
       + C h\|u-u_i^0\|_1^2. \tag{10}
$$

Here “off” means outside the double neighborhood. This follows by Taylor expansion in the profile at $u_i^0$. For the linear kernel difference the first $h$ derivative at the double point has strict sign by (3). Using $u_i^0$ instead of $u_i^h$ in that kernel changes it by $O(h^2)$ by the second variation estimate. The sign persists on a small fixed neighborhood for small $x$ and small slope offsets by smooth dependence of the kernel difference divided by $h$. This is where the sign in (3) is essential.

For precision on absorption, subtract the exact leading maximum and let $E_0$ be the resulting nonnegative leading loss. It is the integral of the absolute leading switching kernel against absolute difference from its maximizing sign. Off the double neighborhood the $L^1$ difference from $u_i^0$ is bounded by $C(\sqrt{E_0}+b(x))$, since the simple zeros have moved by $O(b(x))$. Inside, outside distance $C b(x)$ from the double point the leading sign is unchanged and its modulus bounds squared distance from below up to a constant. This follows from the two cosine factors, each root moving by $O(b(x))$. Thus the mass there is $O(b(x)+ E_0^{1/3})$, and the distance-weighted mass $O(b(x)^2+E_0^{2/3})$ by splitting the integral at distance $C(b(x)+E_0^{1/3})$. In (10) the quadratic term on the double neighborhood is absorbed by its negative linear term for small mass, and by a fraction of $E_0$ otherwise. Consequently, with constants independent of large $K$ for $R$ sufficiently large,

$$
 L_h\le -c_3 K a'T(x)+C h b(x)-E_0/2,\qquad
 |v_h|\le C(a'+ \sqrt{E_0}+ E_0^{2/3}). \tag{11}
$$

For the velocity estimate compare to $u_i^0$ and use vanishing of its leading kernel at the double point. Since $a'T(x)=h b(x)$ this proves the desired sign with room for an error $O((h/\sqrt{a'})v_h^2)$ by taking $K$ large and $h$ small.

For the plus sign use the leading upper-root maximizing sign at $z_i^0+x$. It has $v_h\asymp a'$ by (5) and an $O(h)$ perturbation. Its cost at $p_i^h+q(x)$ differs from zero by $O(h b(x))$, using its $O(b(x))$ distance from $u_i^0$. Thus the plus sign gives surplus at least $c_5 K a'T(x)-C h b(x)$, again sufficient for the same error. For this error on the upper side in (11) one uses $h(a')^{3/2}\le h b(x)\sqrt{\rho}$ for $a'\le\rho\le1$.

## 5. Passing the core and integrating the correction

For $|x|\le 2Rh$, (8) supplies the all-profile slope. For a forward slope take $p_i^h+K_0\sqrt h$. Change the stationary profile on one side of the double point at distances between $D_0\sqrt h$ and $2D_0\sqrt h$. The leading velocity kernel has a simple zero there with nonzero derivative, so choose the side giving a positive increase. Its size is $c_6D_0^2 h+o(h)$ with $c_6>0$ for fixed $D_0$, by integration of the linear term. Taking $D_0$ large depending on $R$ gives $v_h\asymp_R h>0$ throughout this core. At the stationary slope the cost is bounded below by $-O_R(h^{3/2})$ by the quadratic zero, the $O(h)$ kernel perturbations and the second variation bound. Choose $K_0$ sufficiently large for strictly positive surplus of order $h^{3/2}$.

Off fixed neighborhoods of the joins use the slopes

$$
 p(z)+h(P_1(z)\mp\epsilon)
 \tag{12}
$$

for an arbitrary fixed $\epsilon>0$. Taylor expansion over the turn gives $L_h=L_0+hM+O(h^2)$ at the leading slope for $u_z$. For arbitrary signs the same expansion uses their own integrals in $M$. The primitive in (4) adds $(\pi h/2)p'v_h^2+o(h)$ uniformly on these compact sets. All first-order terms are continuous in the sign in $L^1$. Any profiles whose leading loss tends to zero approach $u_z$ in $L^1$ uniformly there, since the zeros are simple and the integrand is linear in the sign. This proves a strictly negative maximum for the minus sign and strictly positive forward value for the plus sign using $u_z$. It also proves the estimates if a root crosses the chosen section, by continuity of the integrals. The function $P_1$ is locally Lipschitz away from the joins. At the joins $M=O(b(x))$ since the first derivative at the stationary profile is zero and the maximizing sign moves by $O(b(x))$ (the stationary $z,p_*$ derivatives vanish). Thus $P_1=O(b(x)/a')$ near the joins. In particular $I_1$ is finite and continuous in $d$ by shifting the joins and using domination.

Here are details of assembling the slopes. Use smooth convex cutoffs, constant outside their transition bands, on $Rh\le |x|\le 2Rh$ and $\rho/2\le |x|\le\rho$. The primitive error beyond the pointwise cost for a slope of Lipschitz constant $L$ on the step is at most $\pi h L v_h^2/2$. At the first band and inside it $L=O_R(h^{-1/2})$. This error is absorbed by (8), using (7), or by the core forward surplus with $v_h=O_R(h)$. In the first band (11) also absorbs it, since $|x|\asymp_R h$. Throughout the inner region away from that band, the bound is $O(1/\sqrt{|x|})$ on steps with $|x|\ge 2Rh$, taking $R$ larger than twice the uniform step bound in units of $h$. Constants at a band can depend on the fixed $R$ since $|x|=O_R(h)$ there. At the outer band, (9) and (12) both equal $p(z)+O_\rho(h)$ with derivatives differing from $p'$ by $O_\rho(h)$ almost everywhere. Hence their blend has exactly the same leading primitive correction there. In overlaps the pointwise cost is affine in the slope. For the forward bound take the profile for the smaller of the two slopes, since its velocity is positive. These observations prove the stated exact signs of (4) for the assembled slopes.

For either assembled slope its integral differs from

$$
 I_0(d)+h I_1(d)
$$

by at most $2\pi\epsilon h+O(h\sqrt{\rho})+O_R(h^{3/2})$ for sufficiently small $h$ at fixed $\rho,\epsilon$. Indeed shifting a join by $O(h)$ costs $O(h\sqrt\rho)$ in the local integral by (5), the core has width $O_R(h)$ and vertical change $O_R(\sqrt h)$, and the integrals of $T$ and $h|P_1|$ have the stated bound. Constants in the $h\sqrt\rho$ estimate are independent of $\rho,\epsilon$ for $0<\epsilon<1$.

If the all-profile integral is positive we can reduce it to zero. In detail, choose a fixed interval away from both joins where the leading upper slope has $v$ bounded away from zero. Subtract a small nonnegative smooth bump there, of adjustable integral. The sign persists because near-maximizers have positive velocity there, and all other profiles have fixed slack. The change in the primitive error beyond the pointwise term is bounded by a constant times $h$ times the bump amplitude. For an integral of order $h$ this is $O(h^2)$, absorbed by the fixed $\epsilon h$ margin in (12). Only this order of reduction is needed.

Finally $I_0(d_*)=0$, $I_0'(d_*)<0$. Put $d_1=-I_1(d_*)/I_0'(d_*)$. For every $\lambda>0$ choose $\epsilon$ and then $\rho$ sufficiently small. At $d=d_*+(d_1-\lambda)h$ the all-profile integral is positive of order $h$, giving equality by §3. For $d\ge d_*+(d_1+\lambda)h$ in a sufficiently small fixed neighborhood of $d_*$ the forward integral is negative, by strict decrease of $I_0$ and continuity of $I_1$. This gives strict improvement by §3. Farther up to $1/2$ use the uniform strict gap of ZC §6. These two bounds squeeze the supremum defining $D(h)$ and give (1), without any connectedness assumption.
