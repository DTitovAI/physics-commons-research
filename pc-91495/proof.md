# A sharp pump prefactor for the detuned complex Lorenz laser

Denis Titov · PC-91495 · assisted by OpenAI Codex

## Answer

For the equations and the intensity-periodicity convention of [proposal 14327](https://github.com/OpenRSI-Foundation/physics-commons/issues/14327),
$$
 \boxed{\displaystyle\lim_{\eta\downarrow0}
 \frac{A_*(\eta)}{\eta^2\exp(16/\eta)}=\frac{\exp(8)}{4096}.}
$$
This is an existence threshold. No assertion of stability or attainment of the infimum is needed.

I use the [analysis of X. Zhang and Z. Cui](https://github.com/DelicateNorman/detuned-laser-pulses/blob/53a8c59ffa6eba265b39f5fcc8f850af69414a8c/proof.md), abbreviated ZC. Their §§3–12 give the necessary leading logarithmic scale and preliminary estimates used below. Their §19 proposes the normalization and explains the angular scale. The idea of three return conditions starting at a peak already occurs in their §§12–16 at fixed excess in the exponent. I sharpen the filtered balance, find the sharp time through a low-intensity valley and close the orbit between two minima by shooting in both directions from one peak. In particular the passage time is determined by both the radial energy and the angular momentum.

## 1. Equations and inputs

Use ZC's fast time $s=t/\epsilon$, $\epsilon=A^{-1/2}$, and
$$
 b=2,\quad c=\sigma+1,\quad l=2\sigma-b,\quad
 \lambda=l/(2b),\quad 2l-c=\eta,\quad d=\eta/c.
$$
Set $x=X/\sqrt A$, $v=x'$, $q=|x|^2$, $w+iL=\bar x v$. For entire bounded solutions put $P_k f(s)=\int_0^\infty k\epsilon e^{-k\epsilon u}f(s-u)\,du$, $y=P_bq$, $m=P_cq$, $B=1-\lambda y$. Elimination gives
$$
 x'=v,\quad v'=(B-q/2)x-\epsilon(c-i)v,\quad
 y'=b\epsilon(q-y),\quad m'=c\epsilon(q-m),\quad L=\epsilon(q-m)/2.
$$
For local shooting impose the last identity at one point. It persists since $L'=\epsilon(w-cL)$. Recover $\sigma Z/A=q/2+\lambda y$ and $Y=X+\dot X/\sigma$. Define
$$
 S=-|v|^2+Bq-q^2/4-\epsilon c w .
$$
The following identities will also hold for the local shooting solutions:
$$
 \begin{split}
 q'&=2w,\qquad w^2+L^2=q|v|^2,\\
 q''&=4Bq-\tfrac32q^2-2S-2c\epsilon q'-2\epsilon L,\\
 S'+c\epsilon S&=\epsilon[(l/2)yq-(\eta/4)q^2+c\epsilon L].
 \end{split} \tag{1}
$$

For example, the $B'q$ term in the derivative of $S$ is $-\epsilon(l/2)(q-y)q$. Combining its quadratic part with $\epsilon c q^2/4$ gives the coefficient $-\epsilon\eta/4$. The plus sign on $\epsilon^2 c L$ follows from $\Re(i\bar x v)=-L$.

For the lower bound consider any sequence of nonconstant intensity periods with $A/(\eta^2 e^{16/\eta})$ bounded above. Write $D_0=\log(1/\epsilon)$ and $\mu=\min y$, attained at $s=0$ after translation. The inputs from ZC, (4)–(12) and §§6–12, are
$$
 D_0\sim8/\eta,\quad \mu=O(\eta),\quad \liminf\mu D_0\ge8,\qquad
 q>0,\quad q,|v|,y,m=O(1).
$$
Indeed their necessary bound is $\liminf\eta D_0\ge8$ and our assumed upper scale gives the reverse. In particular $\epsilon$ is smaller than every fixed power of $\eta$. A second useful consequence of ZC §10 is $\liminf m(0)/\eta\ge1$. In their final block count integrate the same lower pulse areas $8-\zeta$ against the rate $c$ kernel on $[-K/\epsilon,0]$ instead of the rate $b$ kernel. Each full block has length $(1+\nu)D_0/\sqrt{1-2h}+2H$, with fixed $H$ independent of $\epsilon$, and the minimum kernel is asymptotic to the block mean. This gives $\liminf m(0)D_0\ge (8-\zeta)\sqrt{1-2h}(1-e^{-cK})/(1+\nu)$. The same successive limits give 8. We also use their §8 midpoint estimate, with a short derivation below.

## 2. A sharper ceiling on the minimum memory

The critical value here is
$$
 \mu_0=\frac{4\eta}{3l+4\eta\lambda},\qquad
 \frac{8(1-\lambda\mu_0)}{\mu_0}=\frac{6l}{\eta}=\frac8\eta+4 .
 \tag{2}
$$
I claim $\mu\le\mu_0+o(\eta^2)$.

Let $D=P_c(yq)$ and $P=P_c(q^2)$. With $a=c/(2b)$, integration of the filter equations gives
$$
 D=ay^2+(1-a)P_c(y^2),\qquad m=2ay+(1-2a)P_c y .
$$
Consequently $D\ge ay^2$, $D\ge\mu m$ (expand around $\mu$), and $m(0)\le\mu$. Indeed $1/2<a<1$ and
$$
 D-\mu m=a(y-\mu)^2+(1-a)P_c((y-\mu)^2)+\mu(P_c y-\mu).
$$
From (1),
$$
 4S=(1+d)D-dP+O(\epsilon^2).
$$
Retain the filtered $S$ term in the virial identity obtained by applying $P_c$ to $w'$:
$$
 P=\tfrac83(m-\lambda D)-\tfrac43 P_c S+O(\epsilon).
$$
Indeed $P_c w'=c\epsilon(w-P_cw)$ and all the variables are bounded. Thus uniformly on the entire orbit
$$
 S-\frac d3P_c S
 =\tfrac14(1+d+8d\lambda/3)(D-\mu_0m)+O(\epsilon).
 \tag{3}
$$
If $\mu\ge\mu_0+\eta^3$, then $D-\mu_0m\ge (1-\mu_0/\mu)D\gtrsim\eta^4$. Taking a minimum in (3) yields $S\gtrsim\eta^4$. Completing the square in $v$ gives $S\le(1+c^2\epsilon^2/4)q$.

This floor is impossible. On $[-1/\epsilon,0]$, $y\le e^b\mu$. On any interval of length $T$ there with $q<h$ for fixed small $h$, write $x=e^{-\epsilon(c-i)(s-s_0)/2}z$. Then
$$
 z''=(B-q/2+\epsilon^2(c-i)^2/4)z,\qquad |z|''\ge (1-2h)|z|.
$$
For $4\le T\le10D_0$ comparison from the endpoints and a first difference within one of the midpoint give $|x|+|v|\le C_h e^{-\sqrt{1-2h}\,T/2}$ there. Thus every block of length $C\log(1/\eta)$ meets $q\ge h$ for a sufficiently large fixed $C$. A bounded derivative gives fixed positive area per enlarged block. Integrating the kernel for $y(0)$ yields $\mu\gtrsim 1/\log(1/\eta)$, a contradiction. This proves the claim.

On the enlarged window $[-2\eta^{-4},2\eta^{-4}]$ we now have uniformly
$$
 y=\mu+O(\epsilon\eta^{-4}),\qquad m\sim\eta,\qquad
 B=B_*+O(\epsilon\eta^{-4}),\quad B_*=1-\lambda\mu,\qquad S=O(\eta^{4/3}).
 \tag{4}
$$
Indeed $\mu\sim\eta$ by the preceding bounds, and $m(0)\sim\eta$ by §1. For $S$, use $P\le C m$ and $P_c(y^2)\lesssim y^{c/b}\lesssim\eta^{4/3}$ by integrating $\min(C,y(s)e^{b\epsilon u})^2$ against the rate $c$ filter, splitting where the two bounds cross. Here $4/3\le c/b<2$ stays away from 2.

## 3. The time through a valley

Use the intermediate intensity $Q=\eta^{7/6}$. In the window (4) all extrema of $q$ are either peaks near $4B_*$ or minima below $Q$. In fact at a critical point
$$
 S=Bq-q^2/4-L^2/q .
$$
On $[Q,1]$ the identity
$$
 w^2=Bq^2-q^3/4-qS-\epsilon cqw-L^2 \tag{5}
$$
gives $|w|\gtrsim q$ by (4) and absorption of the linear term. Critical points above 1 must satisfy $q=4B_*+O(\eta^{4/3})$ and have strictly negative $q''$. Below $Q$, at any critical point, $q''/2=|v|^2+(B-q/2)q-\epsilon L>0$ since $m\sim\eta$ and $L<0$. The midpoint estimate excludes any subinterval of length $4D_0$ throughout which $q<h$, since $\epsilon m\le C_h e^{-4\sqrt{1-2h}D_0}$ at the midpoint would be impossible by $L=\epsilon(q-m)/2$. On $h\le q\le1$ the speed is bounded below. Above 1, the crossings persist in bounded time: for $q$ up to a fixed small distance from $4B_*$ use (5), and near the top $q''$ is strictly negative and bounded away from zero. Equation (5) also excludes $q>4B_*+O(\eta^{4/3})$. This proves the decomposition into alternating peaks and valleys up to incomplete end pieces, with spacing $O(1/\eta)$.

### Outer flanks

On either side of a peak, down to $Q$, the elapsed time and the two integrals are
$$
 T_{\rm out}=\frac{1}{2\sqrt{B_*}}\log\frac{16B_*}{Q}+o(1),\qquad
 \int q\,ds=4\sqrt{B_*}+o(\eta),\quad
 \int q^2\,ds=\frac{32}{3}B_*^{3/2}+o(\eta). \tag{6}
$$
Compare with $4B_*\operatorname{sech}^2(\sqrt{B_*}s)$ centered at the peak. To $q=1$ the comparison in (1) has error $O(\eta^{4/3})$ on bounded intervals by continuous dependence and transversal crossing. From 1 to $Q$, (5) gives the time element $|dq|/(2q\sqrt{B_*-q/4})$ with relative error $O(\eta^{4/3}/q)$, absorbing the exponentially small terms. Thus the time error is $O(\eta^{4/3}/Q)=o(1)$ and the integral errors are $O(\eta^{4/3}\log(1/Q))$. The omitted areas in the reference tails are $O(Q)$. This proves (6).

### Inner flanks

At a valley minimum put $r=q_{\min}$, $L_r=\epsilon(r-m_{\min})/2$ where $m_{\min}$ denotes the value of $m$ at that time, and
$$
 \alpha=\tfrac12(r+L_r^2/(B_*r)),\qquad
 \beta=\tfrac12(r-L_r^2/(B_*r)).
$$
We have
$$
 \alpha\ge \frac{|L_r|}{\sqrt{B_*}}=
 \frac{\epsilon\eta}{2\sqrt{B_*}}(1+o(1)),\qquad
 S_{\min}=2B_*\beta+o(\alpha).
$$
Also $2B_*\alpha=\sqrt{(2B_*\beta)^2+4B_*L_r^2}$, so $\alpha=O(\eta^{4/3})=o(Q)$ by (4) and absorption of the $o(\alpha)$ term. On either flank up to $Q$, (1) gives
$$
 \sup|S-S_{\min}|\lesssim\epsilon\,O(1/\eta)(\eta Q+\alpha+\epsilon^2)=o(\alpha).
$$
Here $Q=o(\eta)$ is essential. For elapsed time $\tau$ from the minimum in either direction, the solution is
$$
 q(\tau)=\beta+\alpha\cosh(2\sqrt{B_*}\tau)+
 o(\alpha)e^{2\sqrt{B_*}\tau}. \tag{7}
$$
To verify uniformity, use the constant-coefficient equation with forcing $-4B_*\beta$. In the difference equation the forcing is bounded by $o(\alpha)+O(Q+\epsilon\eta^{-4})|q|+O(\epsilon)|dq/d\tau|$. The propagator for position and derivative is bounded by $C e^{2\sqrt{B_*}\tau}$. After multiplying by its inverse exponential, the constant error integrates to $o(\alpha)$ and the variable coefficient has integral $o(1)$ over $O(1/\eta)$ time. Gronwall's inequality proves (7).

At $q=Q$ necessarily $\tau\to\infty$, and hence
$$
 2\sqrt{B_*}\,T_{\rm in}=\log(2Q/\alpha)+o(1).
$$
The inner area is $O(Q)$ by (7), and the integral of $q^2$ is smaller still. Each full peak-to-peak interval therefore has
$$
 \sqrt{B_*}\,T=\log(32B_*/\alpha)+o(1)
 \le\log\frac{64}{\epsilon\eta}+o(1),\qquad
 \int q\,ds=8\sqrt{B_*}+o(\eta). \tag{8}
$$
The errors are uniform over the indicated intervals. Equality to $o(1)$ in the time bound holds if $S_{\min}=o(\epsilon\eta)$, because then $\beta=o(\alpha)$ and $B_*\to1$.

## 4. No advantage from a period with many peaks

Use the interval $[-R,0]$, $R=\eta^{-4}$. The filter equation and minimality give
$$
 \int_{-R}^0 q\,ds=\int_{-R}^0y\,ds+\frac{y(0)-y(-R)}{b\epsilon}
 \le R(\mu+O(\epsilon R)).
$$
The full intervals of (8) cover all but $O(1/\eta)$ time. Positivity, the uniform area lower bound and time upper bound thus imply
$$
 \mu+O(\epsilon R)\ge
 (1-O(1/(\eta R)))\frac{8B_*+o(\eta)}{\log(64/(\epsilon\eta))+o(1)} .
$$
Since $\mu\sim\eta$, (2)–(3) yield
$$
 \log(64/(\epsilon\eta))\ge8B_*/\mu+o(1)\ge8/\eta+4+o(1). \tag{9}
$$
This proves the required lower prefactor for all possible competitors on bounded normalized pump scales. It also applies to an infimum by selecting arbitrarily close competitors.

## 5. Attaining the prefactor asymptotically

Choose $(t,u,j)$ in a fixed closed unit ball in $\mathbb R^3$. These are parameters; the evolution variable is still $s$. Prescribe
$$
 \log\frac{64}{\epsilon\eta}=\frac8\eta+4+t,\qquad
 y_0=\mu_0+\eta^2 u,\qquad
 m_0=y_0+\eta^2 j,\qquad B_*=1-\lambda y_0 .
$$
At $s=0$ start with $w=0$ and $S=0$. This means taking the root near $4B_*$ of
$$
 B_*q_0-q_0^2/4-\epsilon^2(q_0-m_0)^2/(4q_0)=0
$$
and $x_0=\sqrt{q_0}$, $v_0=i\epsilon(q_0-m_0)/(2\sqrt{q_0})$. The root is regular. Integrate to the first minimum on each side, at $s_-<0<s_+$. The following checks ensure that this is legitimate uniformly over the parameter ball.

On $|s|\le100/\eta$ the solutions remain bounded. For example, temporarily impose $q\le10$, $|v|\le10$. The filters then vary by $O(\epsilon/\eta)$, (1) gives $S=O(\epsilon)$, and completing the square in the definition of $S$ bounds $q$ strictly below 6 and $|v|$ below 4 for small $\eta$. This closes the bound by continuation in both directions. Also $q$ cannot vanish since $m\sim\eta$ and the identity for $L$ persists. Thus the outer estimates (6) apply on both flanks of the starting peak. After passing $Q$ there must be a minimum within $4D_0$ on either side by the same midpoint argument (the delay filters need only satisfy their local equations). Each minimum is simple by (1) or the formula for $w'$. In particular the two times depend continuously on the parameters. The proof of (7) applies on these half valleys, with $S=O(\epsilon)$ stronger than the required $O(\eta^{4/3})$.

Crucially each half has
$$
 S(s_\pm)=o(\epsilon\eta).
$$
Indeed integrate (1) from zero. After division by $\epsilon\eta$ the terms from $S$ and $\epsilon L$ are $o(1)$, and up to the orientation sign the remaining limit is
$$
 \frac{4/3}{2}\cdot4-\frac14\cdot\frac{32}3=0
$$
by (6) and the inner area bound. Thus both half valleys attain the sharp time in (8). With $T=s_+-s_-$ and $J_i=\int_{s_-}^{s_+}q^i\,ds$ we have uniformly
$$
 T\sqrt{B_*}=8/\eta+4+t+o(1),\qquad
 J_1=8\sqrt{B_*}+o(\eta),\qquad J_2=\tfrac83 B_* J_1+o(\eta).
$$

Write $\Delta$ for the terminal minus initial value between these minima. Use the continuous residuals
$$
 R_1=\frac{\Delta y}{b\epsilon\eta},\qquad
 R_2=\frac{\Delta m}{c\epsilon\eta}-R_1,\qquad
 R_3=\frac{\Delta S}{\epsilon\eta^2}.
$$
They converge uniformly to
$$
 (-t-8u,\ -8j,\ (16/3)u).
$$
For the first equation multiply $J_1-y_0 T$ by $\sqrt{B_*}$ and use (2). In fact $8B_*-y_0(8/\eta+4+t)=-8\eta u-\eta t+O(\eta^2)$. The second follows from $m_0-y_0=\eta^2j$. For the third,
$$
 R_3=\frac{J_1}{\eta^2}\left(\frac l2y_0-\frac{2\eta}3 B_*\right)+o(1).
$$
The bracket vanishes at $y_0=\mu_0$. The errors from varying the filters are exponentially small even after division by $\eta^2$ and the term from $J_2$ is $o(\eta^2)$ before division. This proves the stated convergence.

Denote the invertible linear limit by $D_{\rm lin}$. The map $p\mapsto p-D_{\rm lin}^{-1}R(p)$ takes the closed ball into itself for small $\eta$. Brouwer gives a zero of $R$, necessarily tending to zero. At this zero both endpoints have the same $y,m,S$ and $w=0$. For fixed $y,m$ the function
$$
 q\longmapsto Bq-q^2/4-\epsilon^2(q-m)^2/(4q)
$$
is strictly increasing on $(0,Q]$, since its derivative is $B-q/2-\epsilon^2(1-m^2/q^2)/4$. Hence the two minima have the same $q$. The ratio $v/x=(w+iL)/q$ agrees, giving return up to a common phase. Equivariance yields an entire bounded trajectory with periodic nonconstant intensity. The recovered $Y,Z$ satisfy the original equations, including the inversion equation by differentiating $q/2+\lambda y$.

Since $t=o(1)$ on these returns, $A=\epsilon^{-2}=\eta^2\exp(16/\eta+8+o(1))/4096$. Together with (9) this gives the claimed limit.
