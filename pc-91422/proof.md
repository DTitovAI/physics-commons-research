# A period comparison for the acceleration-limited inverted pendulum

## 1. Result

For the [PC-91422 problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91422) fix an acceleration bound $A$ and period $P$. Minimize $J=\int_0^P u^2$ over mean-zero Lipschitz velocities with $|u'|\le A$ and lowest periodic eigenvalue zero for $-\partial_t^2+1+u'$. Strict feasibility means a negative lowest eigenvalue is attainable.

**Theorem (partial result).** There is a finite absolute $A_0$ such that for **every** $A\ge A_0$ and **every** strictly feasible period, the boundary minimum is unique up to translation and has the requested odd three-piece form. The cutoff $A_0$ is nonconstructive. We also prove the assertion explicitly throughout
$$
 A\ge 10^6,\qquad AP\ge260000 .
$$
In particular, the period may decrease to zero on the scale $1/A$, or grow without bound. A separate sufficient test below also gives the conclusion, for example, for **$A=64$ and every $P\ge6$**. Constants are conservative.

The comparison underlying the result applies to arbitrary boundary competitors, including any number of negative acceleration blocks. It identifies the cost of a complete traversal of the ground-mode range with a tangent intercept for a family of different periods. No finite-switch hypothesis on competitors is needed.

**Earlier work.** [Zhang and Cui, #14083](https://github.com/DelicateNorman/pendulum-acceleration-threshold/blob/62c7094b4106d57f34010008e21d032f66e17e6e/proof.md) give the variational framework and uniqueness for sufficiently large $A$ at each fixed $P$. [Xie, #15302](https://github.com/zqxie77/physics-commons/blob/0872291187b2cbcd11d75574accb3410dde6b58e/solutions/zqxie77/PC-91422/submission/proof.md) proves the strict threshold and near-onset results. [gitchw, #16029](https://github.com/gitchw/physics-commons-contributions/blob/b55ea79ff169249d2bb411ac5f2451897b501477/pc91422/proof.md) proves finite switching, single-negative-block rigidity and unique matching of the candidate branch. We use that last construction and its monotonicities, §§5–6. Here we prove global optimality by comparison across periods, then control the short-period limit including arbitrarily close approach to onset. Section 7 also uses the switching multiplier from Xie §3 and the single-negative-block rigidity theorem of #16029 §§3–6.

## 2. Branch data and a derivative identity

Take $A>1$. Use the notation
$$
 k=\sqrt{A-1},\quad h=\sqrt{A+1},\quad \delta=k/h,\quad
 \beta=A/(A+1),\quad D(w)=\delta^{-1}\arctan(\tanh w/\delta).
$$
Here is the precise input from #16029. For $y>0$ solve for $w>y$:
$$
 N=2\int_0^1(1-t)\cosh(2y+2t(w-y))\,dt
 =\frac{\sinh^2w-\sinh^2y-(w-y)\sinh(2y)}{(w-y)^2},
 \qquad s=\frac{\sinh(2y)}{2N},\qquad w-y+s=D(w).
$$
The root is unique, smooth and increasing. Put
$$
 B^2=\beta/N,\quad e=B\cosh y,\quad r=h\tanh y\sqrt{1-e^2},
 \quad b=e\sqrt{1-r^2},\quad
 Z=B\sqrt{\cosh^2w+\delta^{-2}\sinh^2w}.
$$
Use $0<y<y_*$, ending where $r$ first reaches one. Then $b$ decreases strictly to zero and
$$
 Q=Q(y)=2\left[\frac{D(w)+w-y}{h}
      +\int_0^{\operatorname{artanh}r}\sqrt{1-b^2\cosh^2 t}\,dt\right]
$$
increases with positive derivative from the critical period to infinity. These are exactly the strictly feasible periods at this $A$ by Xie §1 and #16029 §6.

Denote the branch velocity by $U$ and its scaled positive periodic mode by $z$, with $v=z'$. On the rising half of $z$ they are single-valued functions of height. The three pieces in order from trough to peak are

* free, $b\le z\le e$, $v=\sqrt{(z^2-b^2)/(1-z^2)}$, $U=zv$,
* positive saturation, $z=B\cosh\sigma$, $v=hB\sinh\sigma$, $U=A(\sigma-y+s)/h$, $y\le\sigma\le w$,
* negative saturation, $z=Z\cos(k\theta)$, $v=kZ\sin(k\theta)$, $U=A\theta$, where remaining time $\theta$ runs from $D(w)/h$ down to zero.

Reflection reverses $U,v$. Thus from the peak the order is $-A,+A,$ free, as requested, with $x=z/Z$ and $c=Z^2$. On the free arc $1-z^2>0$ and $0<U'<A$. The branch has zero mean and $z''=(1+U')z$. The primitive $S'=U-zv$ vanishing on the free arc is even about the peak and has $SU'=A|S|$ almost everywhere, as verified in the reconstruction in #16029. In particular
$$
 v^2-z^2-U^2+2A|S|=-b^2 . \tag{1}
$$
Indeed differentiation on each open piece gives zero, the expression is continuous and the trough fixes the constant.

Write $C(Q)$ for the cost of this branch, with no optimality yet assumed. We claim
$$
 C'(Q)=b^2. \tag{2}
$$
Rescale to $\tau=t/Q$ and append the zero quadratic form of $z$ to the cost. With dots denoting $\tau$ derivatives this is
$$
 C(Q)=\int_0^1 [QU^2+Q^{-1}\dot z^2+Qz^2+\dot U z^2]\,d\tau .
$$
All branch data depend smoothly on $Q$ locally, piecewise with smooth moving interfaces. The mode variation cancels by its equation and continuity of $\dot z$. For the velocity first integrate $\dot U z^2$ by parts, avoiding jumps in its integrand. The terms from varying $U$ are $2\int_0^1 \dot S\,\partial_Q U\,d\tau$. Integrate again on each piece. At switches $S=0$, and the periodic ends cancel (choose the trough as origin). On the saturated interiors $\partial_Q\dot U=\pm A$, while on the free part $S=0$. Thus the velocity terms contribute $-2A\int_0^1|S|\,d\tau$. The explicit derivative contributes the integral of $U^2-v^2+z^2$. This proves (2) by (1). Since $b$ decreases strictly, $C$ is strictly concave throughout the strict range.

## 3. A sufficient test against all competitors

Suppose that for an auxiliary parameter $0<y_0<y_*$ we have
$$
 D(w(y_0))\le\tanh w(y_0),\qquad
 \rho_0=b(y_0)/Z(y_0). \tag{3}
$$
If the pair $(P,A)$ is strictly feasible and some admissible drive of nonpositive lowest eigenvalue satisfies
$$
 J/P\le \rho_0^2, \tag{4}
$$
then the branch at $Q=P$ is the unique boundary minimizer up to translation.

First, (3) persists for all $y\ge y_0$ on this branch, since $\arctan t/t$ decreases and $w$ increases. On each such rising half put $R=U/v$, using continuous limits at the ends. Then $0\le R<1$. On the free piece $R=z<1$. On positive saturation
$$
 R=\sqrt{\beta N}\,\frac{\sigma-y+s}{\sinh\sigma}.
$$
This is nondecreasing since $\sigma-\tanh\sigma$ increases and $w-y+s\le\tanh w$. At the switch
$$
 N(w-y+s)^2=\sinh^2w-\sinh^2y+\frac{\sinh^2(2y)}{4N}\le\sinh^2w
$$
because $N\ge\cosh(2y)\ge\cosh^2y$. Hence $R\le\sqrt\beta$. On negative saturation $\theta/\sin(k\theta)$ increases in remaining time, so the same upper bound applies.

A minimizer exists by compactness and the periodic variational principle, and has $J\le P\rho_0^2$ by scaling the trial drive from zero if necessary (Zhang and Cui §2). Let $q$ be its positive periodic zero mode, initially normalized to maximum one. Integration by parts gives
$$
 0=\int_0^P[(q'-uq)^2+(1-u^2)q^2]\,dt .
$$
Thus $P(\min q)^2\le J$. The ratio $\min q/\max q$ is at most $\rho_0$ and strictly positive. By continuity and $b/Z\to0$, there exists an auxiliary $y\ge y_0$ with this same ratio. **Rescale $q$ to have range exactly $[b,Z]$ for that $y$.** No monotonicity of the ratio is required.

On this range define $\Psi(z)=z^2+2S$ using the rising branch of period $Q(y)$. This is single-valued, with $\Psi_z=2R$ extending continuously to the endpoints. Put $K=1-R^2>0$. Equation (1) reads
$$
 z^2-A|z^2-\Psi(z)|=b^2+K(z)v(z)^2.
$$
Add the quadratic form of $q$ to the cost and integrate $u'\Psi(q)$ by parts. This yields
$$
\begin{aligned}
 J&=\int_0^P [(u-R(q)q')^2+K(q)q'^2+q^2+u'(q^2-\Psi(q))]\,dt\\
 &\ge Pb^2+2\int_0^P K(q)v(q)|q'|\,dt\\
 &\ge Pb^2+4\int_b^Z K(z)v(z)\,dz .
\end{aligned} \tag{5}
$$
The last inequality splits the circle at a minimum and maximum, using the total variation of a primitive on each arc. It allows nonmonotone competitors. For the auxiliary branch itself every step is equality, so the last line equals $C(Q)+(P-Q)b^2$. By (2) this is at least $C(P)$, strictly greater if $Q\ne P$. The actual branch at $P$ is feasible, hence equality holds and $Q=P$.

Equality forces monotone traversal in each direction, $|q'|=v(q)$ and $u=R(q)q'$. Each open traversal consumes $\int_b^Z dz/v(z)=Q/2$ by separation of variables. This leaves no time for waiting at either endpoint. Centering at the maximum recovers exactly the original branch and proves the test.

## 4. Fixed bounds and long periods

For any fixed $A$ admitting (3), all sufficiently long periods pass the test. Indeed choose $1<a\le A$ and $T$ such that
$$
 \arctan\sqrt{(a+1)/(a-1)}<\sqrt{a-1}\,T/2<\pi/2 .
$$
Use $u'=-a$ on the centered length $T$, $+a$ on the adjacent lengths $T/2$ on both sides, and zero elsewhere, with $u$ odd and zero outside the pulse. This fits for $P\ge2T$ and costs $a^2T^3/6$. Its lowest eigenvalue is strictly negative. Indeed use the positive cosine $\cos(\sqrt{a-1}\,t)$ on the core and on the complement a matching multiple of $\cosh(\sqrt{a+1}\,(t-P/2))$, taking $T/2\le t\le P-T/2$ there. Replacing the exterior potential by $1+a$ can only raise the form. Integration by parts gives twice the squared join value times
$$
 -\sqrt{a-1}\tan(\sqrt{a-1}\,T/2)
 +\sqrt{a+1}\tanh(\sqrt{a+1}\,(P-T)/2)<0 .
$$

For $A=64$ take $y_0=1/5$. The matching residual $w-y+s-D(w)$ is below $-0.00005$ at $0.371$ and above $0.00008$ at $0.372$. At the lower endpoint $D(w)-\tanh w<-0.003$. Throughout this bracket $1.138<N<1.140$, $r^2<0.26$, $\cosh^2w+\delta^{-2}\sinh^2 w<1.30$. Thus (3) holds and
$\rho_0^2=\cosh^2y_0(1-r^2)/(\cosh^2w+\delta^{-2}\sinh^2w)>0.59$.
For reproducible rational bounds, truncate $\sinh,\cosh$ after degree 18 with error below $2/19!$ on $[0,1]$. For $D$ use the first 12 terms of
$(\tanh w/\delta^2)\sum_{j\ge0}(-\tanh^2w/\delta^2)^j/(2j+1)$ and the next term. Use monotonicity of $N$ in $w$. The accompanying program checks these rational comparisons. With $a=5,T=9/10$ the angle is $0.9>\arctan\sqrt{3/2}$ by the tangent-line bound for arctangent at one. Then (4) holds for $P\ge6$.

## 5. Uniform short-period scale

Let $A\ge10^6$ and $y_0=4/\sqrt A$. We have $w<16/\sqrt A$. To check the upper bracket put $x=16/\sqrt A$. For $0\le t\le x\le0.016$ the power series give $\cosh(2t)\le1+2.1t^2$, $\sinh t\le1.01t$, and $\tanh t\le t-t^3/4$ (also by integrating $1-\tanh^2 t$ with $\tanh t\ge0.99t$). Thus
$$
 N(x,y_0)\le1+2.1(x^2+2xy_0+3y_0^2)/6\le 1+200/A.
$$
Since $s\ge y_0/N$ and $D(x)\le(1+3/A)\tanh x$, the residual at $x$ is at least
$(16^3/4-48-800)A^{-3/2}>0$. The lower endpoint has negative residual as in #16029. Moreover $D(y_0)\le\tanh y_0$: for $t=\tanh y_0/\delta$ one has $t\le1/2$, $t^2/4>2/(A+1)=1-\delta^2$ and $\arctan t\le t-t^3/4$. This gives the first inequality in (3) at the root.

At the root $e^2\ge1-201/A$, $r^2\le(1+1/A)16\cdot201/A<3220/A$, and $Z^2\le1+1024/A$ by the bracket and $B^2\le1$. Consequently the auxiliary parameter is admissible and
$$
 \rho_0^2\ge1-5000/A .
$$

It remains to beat this bound on cost per unit time even for short periods. If $AP\ge260000$, some positive integer multiple $\nu$ of $2\pi/P$ belongs to $[A/40000,A/20000]$ by its interval length. Use period averages denoted by brackets and put
$$
 f(x)=\cos x+\tfrac14\cos 2x,\quad
 a_0=\langle (f')^2\rangle=5/8,\quad
 q(t)=1+\frac{f(\nu t)}{\nu\sqrt{a_0}},\quad
 T_0=\langle q^2 q'^2\rangle,\quad u=\frac{1+\langle q^2\rangle}{2T_0}\,q q'.
$$
Here the averages of functions of the phase are over one phase cycle. The drive has mean zero, $\langle q'^2\rangle=1$ and its quadratic form on $q$ is zero by integration by parts. The nonzero mixed moment $\langle f(f')^2\rangle=3/16$ gives
$$
 T_0\ge1+\frac{3}{8a_0^{3/2}\nu}\ge1+\frac{3}{4\nu},
 \qquad \langle q^2\rangle=1+\frac{17}{20\nu^2}.
$$
Since $\nu\ge25$, the prefactor of $q q'$ is below one, $|q|\le2$, $|q'|\le2$, $|q''|\le3\nu$ and $|u'|\le4+6\nu\le A$. In fact the lowest eigenvalue is negative: equality would force $q''=(1+u')q$, impossible at the highest Fourier harmonic on the right (a nonzero sixth harmonic). Finally
$$
 J/P=\frac{(1+\langle q^2\rangle)^2}{4T_0}
 \le\frac{(1+1/(2\nu^2))^2}{1+3/(4\nu)}
 \le1-\frac1{2\nu}\le1-\frac{10000}{A}.
$$
This proves (4) and the uniform assertion.

## 6. The short-period limit away from onset

To prove the uniform qualitative result, suppose there are bad strictly feasible pairs along a sequence $A\to\infty$. At each pair choose a global minimizer different from the branch up to translation. This is possible because the branch is feasible. By §5 we have $AP<260000$. Write $\epsilon=1/A$, rescale time by $\tau=At$ and pass to a limit of $T=AP$. Below we denote limiting quantities by subscripts or specify them in words.

At onset write $w_c$ for the positive root $D(w_c)=w_c$, $P_c=4w_c/h$. Then
$$
 w_c^2=3\epsilon+3\epsilon^2+O(\epsilon^3),\qquad
 AP_c\to4\sqrt3,\qquad C(P_c)/P_c=1+O(\epsilon^2). \tag{6}
$$
Here $C(P_c)$ is the continuous extension, the cost of the triangle of height $Aw_c/h$. For the expansion, $D(w)/w-1$ is analytic in $\epsilon,w^2$ at zero, with expansion
$$
 2\epsilon+2\epsilon^2-(2/3+2\epsilon)w^2+(2/3)w^4+
 O((|\epsilon|+w^2)^3).
$$
The implicit root is the positive one for small positive $\epsilon$. The cost per time is the squared height divided by three. In particular the limit of $T$ is at least $4\sqrt3$.

### Ground-mode oscillation

Take a positive ground mode $q$, $p=q_t/q$ in physical time, and use dots for $\tau$ derivatives. With $F=\epsilon^{-1}\log(q/\min q)$ the equations are
$$
 \dot F=p,\qquad \dot p=\dot u+\epsilon(1-p^2),
 \qquad \langle p\rangle=\langle u\rangle=0,\qquad \langle p^2\rangle=1 .
$$
The last identity follows by integration, with brackets now denoting the average over the rescaled period. Put $u=p+\epsilon g$, so $\dot g=p^2-1$ and $\langle g\rangle=0$. Since $\int|\dot g|\le2T$ and $|\dot u|\le1$, all of $u,p,g,F$ are uniformly bounded and equicontinuous. On taking subsequences (or identifying circles linearly with the limiting period), they converge uniformly to limits with $u_\infty=p_\infty=\dot F_\infty$, $|\dot p_\infty|\le1$ and the same mean identities.

We have $\max F_\infty\ge3$. In equality the limit consists of repetitions of the critical triangle in velocity. To prove this take a component of $p_\infty\ne0$, and measure height $x$ along the traversal from its initial endpoint, with total change $l>0$. The endpoint speeds vanish. Thus $|p_\infty|\le V(x)=\sqrt{2\min(x,l-x)}$ by the acceleration bound integrated from either end. The time is at least $\int_0^l dx/V=2\sqrt l$, and the integral of squared speed is at most $\int_0^l V\,dx=2l^{3/2}/3$. Summing over components gives the claim, as mean square is one. Equality requires $l=3$ on every component, speed equal to the envelope, and zero time at rest. Each full period of the resulting triangular wave is $4\sqrt3$.

Suppose first that $\lim T>4\sqrt3$. Equality in this oscillation bound is impossible. For the repeated triangles the limiting $g$ is odd about a trough of $F$ and is the same at the ends of each quarter wave, since the integral of $p_\infty^2-1$ over a quarter is zero. More explicitly, with $a=\sqrt3$ the first two quarters have $p_\infty=t$ and $p_\infty=2a-t$ in elapsed scaled time $0\le t\le2a$. The corresponding $g_\infty$ is $t^3/3-t$ on the first and its negative reflection on the second. The next two quarters repeat $g_\infty$ with opposite $p_\infty$. Hence $\langle p_\infty g_\infty\rangle=0$, which would give $J/P=1+o(\epsilon)$. But (2) and $b^2\le\beta$ imply
$$
 C(P)/P\le [C(P_c)/P_c] P_c/P+\beta(1-P_c/P)\le1-c_0\epsilon
$$
for some $c_0>0$ eventually, contradicting minimality.

### Strict calibration for the matching range

Thus $\max F_\infty>3$. At $y=0$ the branch has
$\log(Z/b)=\tfrac12\log(\cosh^2 w_c+\delta^{-2}\sinh^2 w_c)=3\epsilon+O(\epsilon^2)$.
Choose $y>0$ matching $\log(Z/b)=\epsilon\max F$ as in §3. It suffices that $R<1$ on this particular auxiliary branch to apply (5). Since
$$
 Z^2/b^2=
 \frac{\cosh^2w+\delta^{-2}\sinh^2w}{\cosh^2y(1-r^2)}
 \ge 1+\delta^{-2}\tanh^2w ,
$$
we have $w=O(\sqrt\epsilon)$. Pass to limits
$w/\sqrt\epsilon\to W$, $y/\sqrt\epsilon\to Y$ with $W\ge\sqrt3$ (the matching equation gives $w\ge w_c$ since $s\le y$). In these variables
$$
 N=1+\epsilon n+o(\epsilon),\quad n=(W^2+2WY+3Y^2)/3,\qquad
 y-s=\epsilon^{3/2}Y(W+Y)^2/3+o(\epsilon^{3/2}).
$$
The integral formula for $N$ makes the expansion uniform even if the interval shrinks. Expanding $w-D(w)=y-s$ yields
$$
 2W^3-6W=Y(W+Y)^2 . \tag{7}
$$
If $Y=0$, then $W=\sqrt3$, $r^2=o(\epsilon)$ since $1-e^2=O(\epsilon)$, and the matched logarithm divided by $\epsilon$ tends to three. Hence $Y>0$.

On the positive saturation take any sequence $\sigma\in[y,w]$ with $\sigma/\sqrt\epsilon\to X\in[Y,W]$. Then
$$
 \frac{R-1}{\epsilon}\longrightarrow
 \frac{n-1}{2}-\frac{X^2}{6}-\frac{Y(W+Y)^2}{3X}<0. \tag{8}
$$
For the strict inequality put $t=Y/W\in(0,1]$. Equation (7) gives $n-1=W^2 t(5+8t+t^2)/6$. This is less than $[Y(W+Y)^2]^{2/3}$, because $t^{1/3}(5+8t+t^2)/(1+t)^{4/3}$ increases to $14/2^{4/3}<6$ (its derivative has the sign of $5+17t+7t^2+3t^3$). Minimize $X^2/3+2Y(W+Y)^2/(3X)$ over $X>0$ to obtain (8). Choosing a maximizing $\sigma$ proves strict positivity of $K$ for the entire positive saturation eventually. The free and negative pieces were covered in §3 independently of (3), using the switch identity. Comparison (5) gives a contradiction.

## 7. Simultaneous approach to the threshold and to infinite acceleration

It remains that $T\to4\sqrt3$. A mean-zero periodic 1-Lipschitz velocity of mean square one on this limiting circle must be a single triangle. Indeed for extrema $m,M$, range $d=M-m$, and period $T_\infty$, we have $2d\le T_\infty$. The time integral of $(u_\infty-m)(M-u_\infty)$ is at least $2\int_m^M(x-m)(M-x)\,dx=d^3/3$ by the two traversals. Thus the variance is at most
$$
 -mM-d^3/(3T_\infty)\le d^2/4-d^3/(3T_\infty)
 \le T_\infty^2/48=1 .
$$
Equality forces the full range and unit slopes. Translate to a trough of $F_\infty$, so the first two quarters are as in §6, with $F_\infty=t^2/2$ on the first and $F_\infty=3-(2a-t)^2/2$ on the second.

We use Xie's multiplier (6) and a rescaled version of the switch localization in Xie §4. Write the scaled mode of that multiplier as $z^2=c\exp(2\epsilon F)$, now with $c$ the squared value at the trough of the mode. Use $S_t=u-z^2p$ in physical time, with $\dot u=\operatorname{sign}S$ wherever $S\ne0$ almost everywhere. Define
$$
 l=\epsilon+|1-c|,\qquad H=S/(\epsilon l).
$$
On a subsequence let $d_0=\lim(1-c)/l$ and $\gamma=\lim\epsilon/l$, so $|d_0|+\gamma=1$ and $c\epsilon/l\to\gamma$. Then uniformly
$$
 \dot H\longrightarrow d_0 p_\infty+\gamma(g_\infty-2F_\infty p_\infty).
$$
There is always a zero of $S$ by periodicity of the drive and its sign rule. Thus we may take $H\to H_\infty$ in $C^1$ after identifying the periods. On each open interval of limiting slope $+1$ we must have $H_\infty\ge0$, and on each interval of slope $-1$ we must have $H_\infty\le0$. A strict opposite sign on a subinterval would force the opposite slope there before passage to the limit. In particular $H_\infty(a)=H_\infty(3a)=0$.

On the first quarter
$$
 H_\infty(t)=\tfrac32(2\gamma-d_0)+(d_0-\gamma)t^2/2-\gamma t^4/6 .
$$
Hence $d_0\le2\gamma$. This polynomial is strictly positive for $0<t<a$ by concavity in $t^2$ and the endpoint values (if $\gamma=0$, $d_0=-1$). At $a$ its derivative is $a(d_0-3\gamma)<0$. On the second quarter, writing $\theta=2a-t$, the derivative is
$$
 \dot H_\infty=(d_0-5\gamma)\theta+(2\gamma/3)\theta^3<0
 \quad(0<\theta\le a).
$$
Thus the second quarter and the peak have negative sign. The remaining half follows by reflection, since $p_\infty,g_\infty$ are odd about the trough and $F_\infty$ is even. Uniform $C^1$ convergence gives just one crossing near each of $a,3a$. Away from these crossings the only possible extra negative components are near the trough in the exceptional case $d_0=2\gamma$.

There $\gamma>0$ and $c=1-2\epsilon+o(\epsilon)$. On any set where the physical acceleration is $-A$ we have almost everywhere
$$
 S_{tt}=(A-1)z^2-z^2p^2-A
       =-3+2F_\infty-p_\infty^2+o(1).
$$
This is strictly negative uniformly in a fixed small trough neighborhood. A negative component there would have zero endpoint values and be strictly concave, which is impossible. Moreover $\{S=0\}$ cannot conceal a negative block there: $S_{tt}=0$ almost everywhere on that level set by absolute continuity of $S,S_t$. Thus only one negative block remains. The rigidity and matching results of #16029 force exactly the stated branch. This last contradiction proves the existence of the universal $A_0$.

## 8. Scope

The explicit bound $10^6$ in §5 is paired with the restriction $AP\ge260000$. The compactness argument does not identify a numerical cutoff valid all the way to onset. At finite acceleration the interior ratio on a positive saturation can exceed one near onset, so the comparison alone does not settle all strictly feasible pairs. The remaining issue is global exclusion of separated negative blocks at bounded $A$, including the possibility $A\downarrow1$.
