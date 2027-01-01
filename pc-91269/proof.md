# The clamped plate at every positive tension

Denis Titov · Physics Commons PC-91269 · proof for review

## Statement and relation to previous work

For every integer $n\ge2$, every open $\Omega\subset\mathbb R^n$ with $0<|\Omega|=|B_R|<\infty$ and every $\tau>0$,
$$
\inf_{0\ne u\in H^2_0(\Omega)}
 \frac{\int_\Omega [(\Delta u)^2+\tau|\nabla u|^2]}{\int_\Omega u^2}
 \ \ge\ \Gamma(B_R,\tau),
$$
where the right side denotes the same infimum on the ball. No sign assumption is imposed. The claim concerns the inequality only.

This is the comparison asked for in [Freitas and Leylekian, problem (2) and the discussion after Theorem A](https://arxiv.org/abs/2507.07040), including the case where the usual signed rearrangement encounters a flux mismatch. We use the Hessian identity and two tangent comparisons of [Dai, Sun and Zhang (DSZ), §§2–4, zero tension](https://arxiv.org/abs/2612.19965), following the positive-tension shift in [Zhang and Cui, supporting proof for #11396](https://github.com/DelicateNorman/clamped-plate-positive-tension/blob/41ec45c19f5e9983eac1a890318266411c4a2550/proof.md). The latter establish small-tension and selected planar ranges and exhibit failure of their auxiliary test at $n=2,\ \tau R^2=1000,\ r=17/20$. Also see [Haoyu Sun, #12353](https://github.com/OpenRSI-Foundation/physics-commons/issues/12353) and [Yue Ma, #12617, asymmetric flux comparison](https://github.com/yuema137/physics-commons-tasks/blob/8ab222628232f18b1eb8bec6aa09d5007af02265/results/pc-091269-plate-flux/plate-flux.md), which gives the sharp factor in dimensions two and three and for sufficiently large tension in each fixed dimension.

The step here is a pair of variable weights. The forward weight switches to the squared gradient coefficient wherever the original bound is too small. A second maximum controls the two derivative inequalities needed in the reverse direction. Their proof uses a decreasing radial ratio and a dichotomy for the derivative of the radial profile. It covers in particular the intervening range for $n\ge4$. We give the argument in all dimensions, independently of the flux comparison. No numerical verification is used in the proof.

## 1. Radial data

Scale lengths by $R$, so the quotient gains a factor $R^{-4}$ and the new tension is $T=\tau R^2$. Write $\omega=|B_1|$, $m=n-1$, $\nu=n/2-1$. Use subscripts on $J_\nu,I_\nu$ for Bessel and modified Bessel functions. Let $k$ solve
$$
 kJ_{\nu+1}(k) I_\nu(l)+l I_{\nu+1}(l)J_\nu(k)=0,\qquad
 l=\sqrt{k^2+T}
$$
between the first positive zeros of $J_\nu$ and $J_{\nu+1}$. Existence follows by the signs at the endpoints and interlacing. Set $\alpha=k^2,\ \beta=l^2,\ \Lambda=\alpha\beta$. On $0<r<1$ put
$$
 U=r^{-\nu}\left(\frac{J_\nu(kr)}{kJ_{\nu+1}(k)}
              +\frac{I_\nu(lr)}{l I_{\nu+1}(l)}\right),\qquad
 X=\frac{r^{-\nu-1}J_{\nu+1}(kr)}{J_{\nu+1}(k)},\qquad
 Y=\frac{r^{-\nu-1}I_{\nu+1}(lr)}{I_{\nu+1}(l)}.
$$
Use $W=X-Y,\ Z=\beta X+\alpha Y,\ D_b=Z-TW=\alpha X+\beta Y$. Standard Bessel recurrences give
$$
 P=-U'=rW,\qquad nZ+rZ'=\Lambda U,\qquad
 W''+\frac{n+1}r W'=-D_b,\qquad Z''+\frac{n+1}r Z'=-\Lambda W .
 \tag{1}
$$
The profiles extend evenly at zero. Both $X,Y$ are positive, $X$ decreases and $Y$ increases to their common value 1 at the edge. Thus $W,P,U$ are positive in the interior, $U(1)=U'(1)=0$, and $Z'<0$ by (1). The radial function $U$ is a smooth clamped test on the ball with $(\Delta^2-T\Delta)U=\Lambda U$. It suffices to bound every competing quotient below by $\Lambda$.

Write a dot for $r\,d/dr$. Define
$$
 I=-W'/r,\quad V=Z/W,\quad w=-\dot W/W,\quad z=-\dot Z/Z,\quad
 q=\Lambda/V^2,\quad t=T/V,\quad h=1-t,
$$
$$
 a=UZ/W^2,\quad B=Z/I=r^2V/w,\quad p=B-a,\quad
 B_0=hB,\quad d=tB,\quad \lambda=B_0+z-n-2,\quad u=w-z .
$$
Here $u$ denotes a radial difference until §5. In particular $0<z<w$ since $V=(\beta+\alpha Y/X)/(1-Y/X)$ increases, and $V>\beta$ gives $0<q<h$. Directly from (1),
$$
 n=z+aq,\quad
 \frac{\dot I}I=B_0-n-2,\quad
 \frac{\dot w}w=2+u+\lambda,\quad \frac{\dot B}B=-\lambda,\quad
 \frac{\dot q}q=-2u,\quad\dot a=au-wp,\quad
 \dot z=q(au+wp).
 \tag{2}
$$

## 2. Bounds valid through the boundary layer

First $p>0$. As in DSZ, $\log W$ is concave as a function of $r^2$. Indeed the product formula for the normalized $J_{\nu+1}$ makes $\log X$ concave and $1/X$ a power series with nonnegative coefficients before the first zero. The positive series for $Y$ makes $Y/X$ convex. Add the concave function $\log(1-Y/X)$ to $\log X$. The exponential of the tangent at $r^2$ bounds $W(s)$ by $W(r)\exp[-w(s^2-r^2)/(2r^2)]$ for $s\ge r$ up to 1. Integrating $sW(s)$ gives $U<W^2/I$, as required. In particular $\dot z>0$.

The identities
$$
 I=\int_0^1 x^{n+1}D_b(rx)\,dx,\qquad
 -Z'/r=\Lambda\int_0^1 x^{n+1}W(rx)\,dx
$$
have two consequences. Since $\dot D_b/D_b=-z+tu/h\ge-z$ and $z$ increases, $\dot I/I>-z$, hence $\lambda>0$. Also $W/D_b=1/(V-T)$ decreases. Taking the ratio of the integrals yields $z/w\ge q/h$. If $\zeta=z/w$, we also have $\zeta\le\beta/V$ by $-Z'\le-\beta W'$, hence
$$
 qw\le hz,\qquad \zeta^2\le q+t\zeta,\qquad Bq\le n+2.
 \tag{3}
$$
For the last inequality use $Bq=\Lambda W^2/(ZI)\le\alpha X/(-X'/r)$ and $-X'/r=\alpha\int_0^1 x^{n+1}X(rx)\,dx$.

In particular $\dot z=qBw-aqz\le(2+\lambda)z$. Thus $\zeta$ decreases strictly. So does $B/(2-\zeta)$. At 1 we have $z\to n$, $w\to\infty$, and
$$
 B\to\gamma=\frac{Z(1)}{I(1)}=\frac{l I_{\nu+1}(l)}{I_\nu(l)},\qquad a\to\gamma/2.
$$
Indeed $W$ has a simple zero, $U\sim I(1)(1-r)^2/2$, and the recurrence and root equation give $I(1)=(\alpha+\beta)/\gamma$. Since $\dot a=w[(2-\zeta)a-B]$, if $a$ ever reached or exceeded the decreasing comparison $B/(2-\zeta)$ in the interior it would thereafter increase above their common endpoint. Hence
$$
 \dot a<0,\qquad p>a(1-\zeta). \tag{4}
$$
We will need a substitute for $p\le a$. Differentiation gives
$$
 I''+(n+3)I'/r=TI+Z'/r<TI .
$$
Write $y_0=\dot I/I=B_0-n-2$. Then $\dot y_0<Tr^2-B_0 y_0$. Thus $B_0 y_0\le Tr^2$, by comparison with the increasing nonnegative root of $y(y+n+2)=Tr^2$ starting at zero (on any interval above the root $y_0$ would decrease). Consequently
$$
 r\frac{d}{dr}\left(\frac{hW^2}{2I}-U\right)
 =\frac{W^2}{2I}\big[tu-hy_0+2wt\big]>0
$$
since $h y_0\le tw$. The expression in parentheses vanishes at 1, whence
$$
 B_0<2a,\qquad \Delta_p:=p-a<d,\qquad
 0<\lambda=B_0-2-aq<2(a-1)-aq. \tag{5}
$$
In particular $a>1$.

There is extra room if $p>a$ anywhere. In that case $I$ cannot be nonincreasing on the whole interval, since otherwise
$W^2/2=\int_r^1 s W(s)I(s)\,ds\le I(r)U(r)$.
As a function of $r^2$, $I=-X'/r+Y'/r$ is convex. Indeed successive differentiations of $r^{-\mu}J_\mu(kr)$ in $r^2$ raise the order by one with factor $-k/2$, and for the modified function the factor is $l/2$. The required higher orders are positive by interlacing. Hence $I'(1)>0$ and (2), (4) imply
$$
 p>a\ \Longrightarrow\ \gamma>n+2,\qquad a>(n+2)/2 . \tag{6}
$$
For $n=2$ in this case we have additionally $q<7/10$. In fact $l>\gamma>4$ since $I_1(l)<I_0(l)$ by the integral representation. The root relation and the positive higher orders give
$$
 2+\alpha/\gamma=kJ_2(k)/J_1(k)
 =\frac{\alpha}{4-kJ_3(k)/J_2(k)}
 > \frac{\alpha}{4-\alpha/6}
$$
by $kJ_3(k)/J_2(k)=\alpha/(6-kJ_4(k)/J_3(k))$. All these denominators are positive. Already at $\alpha=11$ the rightmost term exceeds $2+\alpha/4$ and grows faster thereafter up to the pole. Thus $\alpha<11$, giving $q<\alpha/\beta<11/16$.

## 3. Two comparison weights

Use the shifted radial calibration of Zhang and Cui. Set
$$
 s=U/P,\quad A=-P'/P=(w-1)/r,\quad
 b=1-sA=\frac{a+wp}{wB}>0,\qquad
 \ell=w+a+1,\qquad L=A+sV+2/r=\ell/r,
$$
$$
 y=\frac{(A+1/r)^2+V}{L}=\frac{w(w+B)}{r\ell},\quad
 f(s(r))=\exp\!\left(\int_r^1(y(x)-A(x))\,dx\right),\quad g=f-s f_s,\quad
 H=L/f^2,\quad K=H'+mH/r .
$$
Since $s'=-b$ and $s$ runs from infinity to zero these definitions are single valued. Primes on radial functions denote $d/dr$. We use
$$
 L(y-A)=bV+1/r^2,\quad
 g=\frac{fw}{\ell}\left(1+\frac{p}{a+wp}\right),\quad
 Kf^2=A^2+m/r^2+2V+\Lambda s^2-T,\quad K'=2yH'. \tag{7}
$$
For instance use $f_s=f(y-A)/b$ and differentiate with
$A'=A^2-m A/r-m/r^2+V-T$ and $V'=(A-m/r)V+\Lambda s$ from (1). For $S=Kf^2$ the last identity follows from $S'/2-AS=-myL/r$.

Write
$$
 N=B-2=\lambda+aq+d,\quad D=z+w\lambda,\quad
 F=a+1+wp,\quad E=D-w(p-1)=wa(1-q)-u-wd .
$$
Then $\dot f/f=-F/\ell,\ \dot\ell=\ell u+E$ and
$$
 M=r^2 f^2 H'=\ell u+D+F=\ell(1+u)+E+2w(p-1)>0.
$$
For a locally Lipschitz increment $\delta$ put
$$
 \theta_\delta=f^2 w(w+2+\delta)/\ell^2,\qquad
 C_\delta=\frac{r^2\ell^2}{w}(y'-\theta_\delta H'),\qquad
 D_\delta=C_\delta-\frac{r^2\ell^2}{2w}\theta_\delta'H .
$$
Equations (2), (7) give, at differentiability points,
$$
\begin{aligned}
 C_0 &= N F+(a-p)D=(a+1)N+(a-p)z+w[a\lambda+p(aq+d)],\\
 D_0 &=(aq+d)F-(p-1)z,\qquad C_0-D_0=\ell\lambda+(a-1)D>0,\\
 C_\delta&=C_0-\delta M,\qquad
 D_\delta=D_0-\delta F-\frac{\ell}{2}[\dot\delta+\delta(\lambda+u)] .
\end{aligned} \tag{8}
$$
Here $D_0$ denotes the scaled derivative expression, distinct from the radial source $D_b$. To check the first two lines differentiate $ry=w+w(p-1)/\ell$ and $rH=\ell/f^2$ using $\dot p=-B\lambda-au+wp$. For the last line one can differentiate $(\theta_\delta-\theta_0)H^2=w\delta/(r^2 f^2)$.

### 3.1. The reverse direction

We prove $C_\delta,D_\delta\ge0$ for the **maximum** of two increments,
$$
 \delta_*=\max\left\{\delta_q=\frac{Nq}{n},\quad
 \eta=\frac{1-2a/p}{w}\right\}.
$$
It suffices to test $\delta_q$ everywhere and $\eta$ where $p>2a$, since the maximum is locally Lipschitz and uses an active derivative almost everywhere.

For $C_{\delta_q}$ use $E\le\ell a(1-q)$ in the subtracted term to obtain
$$
\begin{aligned}
 C_{\delta_q}
 &=\frac Nn[\ell(n-q(1+u))-qE]+(a-p)D+w(p-1)N(1-2q/n)\\
 &\ge \frac{N\ell}{n}[q(n-1)+z-wq]+(a-p)D+w(p-1)N(1-2q/n).
\end{aligned}
$$
The first summand is positive. For $1\le p\le a$ the other two are nonnegative. For $p<1$, (4) gives $D/w\ge\zeta>1-p$ and $a-p>N$. Finally for $p>a$ the last two divided by $w$ are bounded below by
$$
 (p-1)N(1-2q/n)-\Delta_p(2a-1-aq).
$$
This is positive. Indeed $(p-1)N/\Delta_p\ge(3+2\sqrt2)(a-1)$ by expanding with $p=a+\Delta_p$. For $n\ge3$ replace $1-2q/n$ by $1-2q/3$ and check the resulting linear lower bound at $q=0,1$ using $a>2$. For $n=2$ use $q=0,7/10$ by (6) and the subsequent bound. At $7/10$ one uses $0.3(3+2\sqrt2)(a-1)>1.3a-1$ for $a>2$.

For the second derivative condition, $\dot N=-B\lambda$ gives
$$
 D_{\delta_q}=[(a-N/n)q+d]F-(p-1)z+
       \frac{q\ell}{n}(\lambda+Nu/2).
$$
For $p\le1$ this is positive since $N\le a-1$. For $p>1$ we use
$$
 n(z-wq)\le q\ell(w-z)+ntw. \tag{9}
$$
Indeed subtracting $q(w+a)(w-z)$ from the left gives
$z^2-qw^2+aq(2z-w-wq)\le tw(z+aq)$ by (3) and $2\zeta-1-q\le\zeta^2-q\le t\zeta$. Now $F=\ell+w(p-1)$ and $2(p-1)=N+\Delta_p$. Thus
$$
 D_{\delta_q}\ge q\ell+[(a-1-N/n)q+d]F-\tfrac12 Ntw
                  -\tfrac12(\Delta_p)_+(z-wq).
$$
When $\Delta_p\le0$, $N\le2(a-1)$ and $F>w$, while $Nt<d$. Otherwise $a-1-N/n\ge-\Delta_p/n$ and the last two losses total at most $dw$ by (5). In this case $F>2w$ by (6), so $(1-q/n)dF>dw$. This proves both signs for $\delta_q$.

For $\eta$ only the region $p>2a$ matters. Here $a>2,\ \Delta_p>a,\ d>\Delta_p$ and
$$
 w>z=n-aq>n-(n+2)/3\ge 2/3
$$
by (3). Thus $D/w<2a-1$ by (5) and
$$
 C_0\ge N(a+1)+w\Delta_p(p-1),\qquad
 \eta M\le M/w\le w+3a+p+\tfrac32(a+1).
$$
The first estimate uses $pN-\Delta_p(2a-1)-\Delta_p(p-1)=2a(a-1)$, and the second uses $u<w$. The first lower bound exceeds the last upper bound. To see it, the difference increases in $w$, so substitute $w=2/3$, $a=2+x$, $\Delta_p=a+y_1$ with $x,y_1\ge0$. The resulting polynomial has nonnegative coefficients and constant $5/6$.

For $j=a/p<1/2$, $\dot j=(1+j)[j(u+\lambda)-w]$. Consequently
$$
 D_0-D_\eta=\eta(F-\ell)-\ell\dot j/w
 \le p-1+\tfrac32\ell,\qquad
 D_0\ge\Delta_p(a+1)+w[p\Delta_p-p+1].
$$
Again the latter bound is larger by the same substitution (constant $5/6$). This finishes the reverse weight.

### 3.2. The forward direction

The exact excess
$$
 \frac{\ell^2g^2}{f^2w}-(w+2)
 =\frac{w(1-2j)-2j^2}{(w+j)^2},\qquad j=a/p,
$$
is at most $\max(0,\eta)$. In particular $g^2\le\theta_{\delta_*}$. Also $g^2\le y/H=\theta_N$: a positive excess requires $p>2a$, where $1/w<3/2<N$. Define $\theta_+=\max(\theta_0,g^2)$. Then $y'\ge\theta_{\delta_*}H'\ge\theta_+H'$ by §3.1.

The crucial property is that $\theta_+$ is nondecreasing. This holds for $\theta_0$ by (8). Wherever the other branch is larger we have $j<1/2$. Since $g=(fw/\ell)(1+1/(w+j))$, its logarithmic derivative there is
$$
 \frac{\dot g}g
 =\frac{u+(a+1)(1+\lambda)}{\ell}
 -\frac{w(1-j)+(w+j+j^2)(u+\lambda)}{(w+j)(w+j+1)} .
$$
For $0<j\le1$ the second fraction is at most $(1+u+\lambda)/(w+1)$, using $(w+j+j^2)(w+1)\le(w+j)(w+j+1)$. Subtracting this bound from the first fraction leaves $a(z+w\lambda)/[\ell(w+1)]>0$. This proves the property, including switches by local absolute continuity.

## 4. Tangent inequality

For every $0<r,\sigma<1$,
$$
 K(\sigma)-K(r)-2y(r)[H(\sigma)-H(r)]
 \ \ge\ g(r)^2[H(\sigma)-H(r)]^2. \tag{10}
$$
For $\sigma\ge r$ integrate $K'=2yH'$ using $y(x)-y(r)\ge\theta_+(r)[H(x)-H(r)]$ for $x\ge r$. For $\sigma\le r$ fix $\sigma$, put $h_1=H(r)-H(\sigma)$ and subtract $\theta_{\delta_*}(r)h_1^2$ from the left of (10). The difference starts at zero and has derivative almost everywhere
$$
 2 h_1\frac{w}{r^2\ell^2}
 \left[(1-h_1/H)C_{\delta_*}+(h_1/H)D_{\delta_*}\right]\ge0 .
$$
This proves (10). At zero, $P\sim W(0)r,\ s\sim c/r,\ y=O(r),\ A=-1/r+O(r)$, hence $f\sim c_1/r,\ H\sim c_2 r$ with positive constants. All these expansions follow from even analytic profiles after extracting the displayed powers. In particular $K$ extends continuously and (10) also holds for $\sigma=0$. At $r\uparrow1$, $s\sim(1-r)/2$, $A=1/(1-r)+O(1)$ and $V=O(1/(1-r))$. Thus $b\to1/2$ and $y-A=(bV+1/r^2)/L$ stays bounded, justifying the integral for $f$ and giving $f(0)=1$ in the $s$ variable.

## 5. Passage to an arbitrary open set

Take a nonzero real smooth test function $v_0$ compactly supported in the scaled open set and extend by zero. Write $v=|v_0|,\ R_1=|\nabla v_0|$. Set $\Phi=R_1 f(v/R_1)$ by continuous extension. On $vR_1>0$ take $r$ from $s(r)=v/R_1$, put $e=\nabla v/R_1$ and use the Frobenius norm for
$$
 Q=D^2v-R_1[(A+1/r)ee^{\mathsf T}-\mathrm{Id}/r],\qquad
 \mathcal W=(2R_1/r)\nabla v .
$$
The shifted Hessian identity is
$$
\begin{aligned}
 \nabla\Phi &=y\Phi e+gQe,\\
 |D^2 v|^2+TR_1^2-\Lambda v^2+\operatorname{div}\mathcal W
 &=2H\Phi e\cdot\nabla\Phi-K\Phi^2+|Q|^2 .
\end{aligned} \tag{11}
$$
For a direct check, $\nabla R_1=Qe+AR_1 e$ and $\nabla s=be-sQe/R_1$. Use $(1/r)_s=1/(br^2)$. In the second line the trace terms in $Q$ cancel. The coefficient of $2R_1 e\cdot Qe$ is $A+2/r-s/(br^2)=Lg/f$, and the constant times $R_1^2$ has coefficient $A^2+m/r^2+T-\Lambda s^2+2(2A-m/r)/r+2/r^2=2Ly-Kf^2$.

Use $|Q|^2\ge|\nabla\Phi-y\Phi e|^2/g^2$. After expanding the square, the coefficient of $e\cdot\nabla\Phi$ is $2\Phi(H-y/g^2)\le0$. Replacing this occurrence by $|\nabla\Phi|$ gives a lower bound. Completing the square in $|\nabla\Phi|-y\Phi$ and using (10) bounds the left side of (11) below by
$$
 2H(\sigma)\Phi|\nabla\Phi|-K(\sigma)\Phi^2,\qquad 0\le\sigma<1. \tag{12}
$$

Here are details at the exceptional sets. Both $\Phi$ and $R_1/r$ are Lipschitz, as functions of $(v,R_1)$ in the nonnegative quadrant. Their profiles $f(s)$ and $1/r(s)$ have bounded derivatives at $s=0$ and are of the form $c_3s+O(1/s)$ with differentiable expansions at infinity by §4. This bounds both partial derivatives of each homogeneous extension. On $\{v>0,R_1=0\}$ the Hessian vanishes almost everywhere by the level-set property for first derivatives, as do $\nabla\Phi$ and the divergence there. Moreover $K(0)\lim_{s\to\infty}(f/s)^2\ge\Lambda$ by (7), and $K$ increases. Thus (12) still holds almost everywhere there. On $\{v=0\}$ the original derivatives vanish almost everywhere and so does $\Phi$.

The integral of the ordinary divergence over $\{v>0\}$ is nonpositive. Indeed integrate on $\{v>\epsilon\}$ for regular positive levels tending to zero. There the outward flux is $-2R_1^2/r\le0$, with the vector field Lipschitz on each sign region. Its divergence is bounded uniformly off the nodal set on the compact support by the preceding Lipschitz bound. This gives the sign in the limit, with no assumption about smoothness of the nodal set.

Finally put $\rho(t)=(|\{\Phi>t\}|/\omega)^{1/n}$ and choose $\sigma=\rho(\Phi)$ in (12). The radii are bounded away from 1 since the support is compactly contained in an open set of volume $\omega$. By coarea and isoperimetry,
$$
 \int 2H(\rho(\Phi))\Phi|\nabla\Phi|
 \ \ge\ \int_0^\infty 2t\,n\omega\,\rho(t)^{n-1} H(\rho(t))\,dt .
$$
For each $t$ we have
$$
 \int_{\{\Phi>t\}}K(\rho(\Phi))\le
 \int_0^{\rho(t)}K(x)n\omega x^{n-1}\,dx
 = n\omega\rho(t)^{n-1}H(\rho(t)).
$$
Indeed, within this superlevel set, the measure of points with $|\{\Phi>\Phi(x)\}|>b_1$ is at most $(|\{\Phi>t\}|-b_1)_+$ for $b_1\ge0$. These points form a lower segment of the levels above $t$ and each such point has more than $b_1$ measure strictly above it. Equivalently take the union over qualifying levels $s>t$ of the nested sets $\{t<\Phi\le s\}$. This proves the inequality for increasing $K$ even with plateaus. The equality uses $(x^m H)'=x^m K$. Multiplication by $2t$ and integration show that (12) has nonnegative integral. Since $\int |D^2v_0|^2=\int(\Delta v_0)^2$ by integration by parts, (11) and the flux sign give the asserted lower bound by $\Lambda$. Density in $H^2_0$ and scaling finish the proof. $\square$
