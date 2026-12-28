# A finite offset for the Kompaneets loss clock

Denis Titov (DTitovAI) · PC-91233

## 1. Result and strategy

In [PC-91233](https://openrsi.foundation/openrsi-physics/commons/p/PC-091233/) let
$$
 q(x)=x^2/(e^x-1),\quad N_*=\int_0^\infty q,\qquad
 n(x,0)=(1+\delta)q(x/2)/2 .
$$
Use the nonnegative solution of
$n_t=[x^2n_x+(x^2-2x)n+n^2]_x$
specified there, with no boundary data at zero. Write $t_\delta$ for the first loss time (infimum of the times when mass is strictly below its initial value). Put
$$
 \lambda=\sqrt2,\quad v=3-2\lambda,\quad b=3/(2\lambda),\quad
 L=\log(1/\delta).
$$

**Theorem.** There is a finite real constant $C_*$ such that
$$
              v t_\delta=L-b\log L+C_*+o(1).
$$
This answers the limit question. We do not evaluate the constant.

We build on the two-term bounds and barriers of Zhang and Cui [Z]. We give the needed estimates with their derivations below. The new steps are selection of a common critical wave by a half-line heat moment, matching its small excess to a bounded bulk solution, and transferring strict order at an early time to weak order at the loss endpoint. The last step avoids any continuity assumption about hitting times under interior convergence. The leading-edge approach is related to [N], but we work directly with the variable coefficients and the cumulative nonlinear gradient term.

## 2. Moving variables and comparison

Use [K, Thm 2.1, Lemmas 2.5–2.6, Props 2.9–2.11] for the solution, interior regularity, flux balance, continuity into $L^1$, and nonincreasing mass. We also include $\delta=0$. With $Q(x)=\int_0^x q$, use [Z, §§4–7]'s deficit
$$
 D_\delta(x,t)=\int_x^\infty (n-q)-\delta N_*,\qquad
 D_\delta(x,0)=Q(x)-(1+\delta)Q(x/2).
$$
Its value at zero is minus the mass lost, also after onset. At infinity its limit is $-\delta N_*$, uniformly on bounded time intervals. Integrating the flux from the right, using $J(q)=0$, gives
$$
 D_t=\mathcal L D-D_x^2,\quad \mathcal L=x^2\partial_{xx}+B\partial_x,
 \quad B=x(X-2),\quad X=x\coth(x/2).
 \tag{1}
$$
Throughout, $D_x=q-n\le x,\ D\le Q\le x^2/2$. Subscripts on $D$ other than $x,t$ denote excesses.

Comparison applies to bounded sub- and supersolutions with initial and right-end order if their derivatives are bounded **above** by $C x$ near zero. Indeed the difference has drift $B-U_x-V_x\ge-C'x$ there. Subtract $\varepsilon e^{Kt}(1+1/x)$ from the sub-minus-super difference and take $K$ large for the linear operator, then let $\varepsilon\downarrow0$. On the full half-line used here the drift has the same lower bound globally. On a finite interval a bound away from zero suffices on its remaining compact part. Strict upward derivative jumps in the subsolution exclude a positive maximum there. Continuity gives order at zero afterwards. This also works for the linear differences below. Thus $D_0\ge0$, $D_\delta$ decreases with $\delta$, and it is concave in $\delta$ since convex combinations are subsolutions by convexity of the gradient square. In particular
$$
 0\le h_\delta=(D_0-D_\delta)/\delta\le N_*,\qquad
 h_\delta\le h_{\delta'}\quad(0<\delta\le\delta').
 \tag{2}
$$
The constant bound follows by comparing with $D_0-\delta N_*$.

Fix a sufficiently large $T_0$, put $T=t+T_0,\ R=vT+b\log T,\ r=e^{-R}$, and use $y=\log(x/r)$. Write $H_\delta(t,y)=D_\delta(x,t)/x^2$, $A(H)=2H+H_y=D_x/x$. Then
$$
 H_t=H_{yy}+(3-R')H_y+2H-A(H)^2+(X-2)A(H).
 \tag{3}
$$
We use interior parabolic compactness in these variables where $H$ is uniformly bounded and $x$ bounded. Indeed $e^{-H}$ eliminates the squared derivative, leaving a heat equation with smooth bounded drift and reaction functions of this variable and the local coefficients. The usual interior heat estimates (bounded drift, then Hölder estimates and bootstrapping) give compactness with derivatives on smaller cylinders. In particular $|H_y|\le C\sup |H|$ on a smaller cylinder, by applying the linear estimate to $e^{-H}-1$ whose reaction vanishes at zero. Differences of solutions of (3) satisfy linear equations with locally bounded smooth coefficients under these same bounds. All uses below stay away from the initial time.

Set $w=(x/(2\sinh(x/2)))^2,\ P=\int_0^x w,\ P_\infty=\int_0^\infty w$. Then $\mathcal LP=0$, $P\sim x$ at zero and $P_\infty\in(0,\infty)$. We use $0\le X-2\le x^2/6$, obtained by differentiating $(1+u^2/3)\sinh u-u\cosh u$ at $u=x/2$ and using $u\ge\tanh u$.

## 3. Input estimates and their scope

Here are the barrier consequences from [Z] in our notation. Constants in bounds are independent of small excess. For some fixed small $\kappa>0$,
$$
\begin{split}
 0\le H_0(t,y)&\le C(1+y)e^{-\lambda y}
       \exp[-(1+y)^2/(4(T+\sqrt T))]\quad(t\ge1,\ y\ge0),\\
 D_\delta&\ge c x^2\quad(y\le-1,\ \delta/r\le\kappa),\\
 D_\delta&\ge-C\delta P\quad(\delta/r\le\kappa).
\end{split}\tag{4}
$$
Let $t^0(\delta)$ solve $r(t^0)=\delta$. Then
$$
                  |t_\delta-t^0(\delta)|\le C .\tag{5}
$$
Here and below $r(t)$ uses $T=t+T_0$. For clarity we verify these inputs, including the strength of the left plateau.

**Upper comparison** [Z, §§8–10]. For $0<c_1<N_*/P_\infty$, $W=D_\delta+c_1\delta P$ satisfies $W_t\le\mathcal LW$ and initially $W\le Cx\sqrt w$ by the explicit tails. With $z=\log x$, conjugating $\mathcal L$ by $\sqrt w$ gives $\partial_{zz}-\partial_z-V$, $V=2-X+x^2/4\ge x^2/12$. Through time one use $Cx\sqrt w\exp(Kt-t\log^2(1+x))$ as upper barrier. Its residual divided by itself is bounded below by $K+V-C(1+\log^2(1+x))$ since the first two $z$ derivatives of $\log(1+x)$ are bounded. At either endpoint comparison follows from the limits, adding a small increasing positive constant if needed.

After time one, on $y\ge0$ through $\delta/r\le M$, divide by $x^2\sqrt w e^{-\lambda y}$. The linear residual becomes $\mathcal Q+V$, with
$\mathcal Q=\partial_T-\partial_{yy}+(b/T)\partial_y-3/(2T)$.
Use
$$
 C(1+M)e^{-8/\sqrt T}(1+y)e^{-(1+y)^2/(4S)},\quad S=T+\sqrt T.
$$
This dominates the initial slice by the preceding tail and the edge by $D\le x^2/2$. With $Y=1+y$ its $\mathcal Q$-ratio is
$$
 4T^{-3/2}+(S'-1)Y^2/(4S^2)+3/(2S)-3/(2T)
               +(b/T)(1/Y-Y/(2S))>0
$$
by completing the square. Comparing in the original variable at infinity proves the first bound with $\delta=0,M=1$ and also the stated upper comparison for $W$.

**Lower comparison** [Z, §§12–18]. On $0\le y\le l=T^{3/4}$ take
$$
 F=y+1/4+e^{-y}/20,\quad G=e^{-(y-b)^2/(4T)},\quad
 d=T^{-1/4}/8,\quad \xi=1-e^{d(y-l)},\qquad
 H=\epsilon e^{-\lambda y}GF\xi .
$$
Extend $H$ constantly to the left and by zero to the right. For $U=x^2H$, the linear part of the residual divided by $x^2$, omitting $X-2$, is $\epsilon e^{-\lambda y}\mathcal Q(GF\xi)$. Direct product differentiation gives
$$
 \mathcal Q(GF)/G=-F''+(yF'-F)/T-b(y-b)F/(2T^2)
                   \le-c(e^{-y}+T^{-1}).
$$
The additional term beyond $\xi\mathcal Q(GF)$ is
$$
 GF d(1-\xi)[l'-(d'/d)(y-l)+d-y/T+2F'/F].
$$
For $y\ge15l/16$ the bracket is $\le-c d$, and elsewhere $1-\xi\le e^{-\sqrt T/128}$. Consequently
$$
 -\mathcal Q(GF\xi)/G\ge c S_0,\qquad
 S_0=\xi(e^{-y}+1/T)+d^2(1-\xi)F\ge c'/T.
$$
Since $|A(H)|\le C\epsilon e^{-\lambda y}GF[\xi+d(1-\xi)]$, its square costs at most $C\epsilon^2 e^{-\lambda y}G S_0$ using $\lambda>1$. The $X-2$ error is smaller for large $T$ since $x\le e^{-vT/2}$. Also $U_x\ge-Cx e^{-c l}$ here by positivity of $A(H)$ for $y\le l/2$. On the plateau $H\sim3\epsilon/10,\ H_T=o(\epsilon)$, so the residual divided by $x^2$ is at most $-c\epsilon$ for small fixed $\epsilon$. Both derivative jumps are upward, by $F'(0)/F(0)>\lambda$ and $\xi_y(l)<0$.

Subtract $\eta P\rho(y)$ from $U$, where $\rho$ is a smooth nondecreasing cutoff from zero to one on $[-1,0]$ and
$$
 \eta=\delta M_0\exp\!\left(C\int_0^t(e^{-c l(s)}+2M_0\delta/r(s))\,ds\right).
$$
Choose $M_0P\ge Q(x/2)$. With $T_0$ large and $\kappa$ small the exponential stays below two by $R'\ge v$. On $y\ge0$ the extra residual is $-\eta' P-2\eta w U_x+\eta^2 w^2\le0$ by the derivative bound, $P\ge c r$, and $P\ge c x$ on the support of $U$. Choose $C$ large first. On the cutoff strip the extra residual divided by $x^2$ is at most $C'(\eta/r+(\eta/r)^2)$ by differentiation, absorbed by the plateau. Initial comparison uses $D_\delta(x,0)\ge c_0 x^2$ uniformly at small $x$, with $\epsilon$ small and $T_0$ large, and the full subtraction outside the support. This proves (4) and no loss while $\delta/r\le\kappa$.

**Late stop** [Z, §§10–11,19]. At $\delta/r=M=m e^{Y_0}$ take $x_0=\delta/m$, so $y=Y_0$. The upper comparison gives
$$
 D_\delta(x_0,t)/x_0^2\le C(1+M)(1+Y_0)e^{-\lambda Y_0}-c_1m/2\le-64
$$
for $m$ large, then $Y_0$ large. Before loss this gives $\int_0^{x_0} n\ge64x_0^2$. For $a_0=2x_0$ the triangular moment $Z=a_0^{-2}\int_0^{a_0}(1-x/a_0)n$ then exceeds or equals eight. Until loss,
$$
 Z'=a_0^{-3}\left(a_0^2 n(a_0)+\int_0^{a_0}[n^2+(x^2-4x)n]\right)
             \ge Z^2/2-8/3 .
$$
This follows by integrating (1) using $D(0,t)=0$ and $D_x=q-n$, or by flux balance, integrating first away from zero and using boundedness for the term $x^2n$. The inequality uses $4xn\le n^2/2+8x^2$ and Cauchy–Schwarz. Blowup within one time unit would contradict finite-time boundedness, so loss occurs by then. Both stops are within bounded time of $t^0$, proving (5).

## 4. The critical wave has one translation

The following heat-kernel argument keeps track of the leading-edge coefficient. On the half-line $y\ge0$ let
$$
 F(t,y)=\chi(y/T)e^{\lambda y}H_0(t,y),\qquad g=T^{-3/2}F ,
$$
with a smooth cutoff equal to one up to $v/4$, zero from $v/2$, and between zero and one. This $F$ replaces the auxiliary function of §3. For large $t$,
$$
 g_t=g_{yy}-(b/T)g_y+T^{-3/2}f(t,y),\quad
 |f|\le C e^{-\gamma y},\quad |g(t,0)|\le CT^{-3/2},
 \quad\|g\|_1\le CT^{-1/2},\quad \|g\|_\infty\le C/T .
 \tag{6}
$$
Here and below a positive exponent $\gamma$ may be decreased. Indeed before cutting off, the source after conjugation in (3) is $e^{\lambda y}[(X-2)A(H_0)-A(H_0)^2]$. On the support $x\le e^{-vT/2}$. By the interior estimate in §2 on unit cylinders and (4),
$$
 |H_0|+|(H_0)_y|\le C(1+y)e^{-\lambda y}e^{-c y^2/T}
$$
there (using boundedness across $y=0$). Thus even the cutoff derivative terms decay exponentially on their support, where $y\ge vT/4$. The norm bounds follow by Gaussian integration.

We claim there is a scalar $a_c$, common to all time sequences, such that for each fixed $y>0$
$$
             \limsup_{t\to\infty}|F(t,y)-a_c y|\le C
 \tag{7}
$$
with the **same** $C$ for all $y$. Use the half-line Dirichlet heat kernel
$$
 K_\tau(y,z)=k_\tau(y-z)-k_\tau(y+z),\qquad
 k_\tau(w)=e^{-w^2/(4\tau)}/\sqrt{4\pi\tau},\quad
 P_\tau(y)=\partial_z K_\tau(y,0).
$$
Start the representation at fixed large $t_1$, integrate the drift by parts in $z$, and multiply by $T^{3/2}$. The early contributions, initial data and $t_1\le s\le t/2$, converge to $a_c y$ where
$$
 \sqrt{4\pi}\,a_c=\int z g(t_1,z)\,dz+
 \int_{t_1}^\infty\left[
 g(s,0)+T_s^{-3/2}\int z f(s,z)\,dz+
 (b/T_s)\int g(s,z)\,dz\right]ds ,
$$
$T_s=s+T_0$. Indeed $\tau^{3/2}K_\tau\to yz/\sqrt{4\pi}$, and the corresponding limit for $\partial_z K_\tau$ is $y/\sqrt{4\pi}$, including at $z=0$. The same expressions times an absolute constant dominate by the Gaussian second derivative bound and reflection. Equation (6) gives integrability for dominated convergence.

On $s\ge t/2$, boundary and source terms are uniformly bounded after rescaling since
$\int_0^\infty P_\tau(y)d\tau=1$ and
$\int_0^\infty K_\tau(y,z)d\tau=\min(y,z)$.
For the drift, $\|\partial_z K_\tau(y,\cdot)\|_1\le C/\sqrt\tau$ gives a bound
$CT^{3/2}T^{-2}\int_0^{t/2}\tau^{-1/2}d\tau\le C'$.
This proves (7) without assuming convergence of the boundary value.

Take any late time translates of $H_0$. By (3)–(4) they subconverge locally smoothly to an entire solution $H(s,y)$ with $X=2,R'=v$ in (3). Uniformly in $s$ it satisfies
$$
 0<H\le1/2,\qquad H(s,-\infty)=1/2,\qquad
 e^{\lambda y}H(s,y)=a_c y+O(1)\quad(y>0).
 \tag{8}
$$
For positivity and a positive lower bound on compact $y$-intervals use the plateau and the strong maximum principle, also on any sequence of time translates. For the left limit, further translate to $y\to-\infty$. Any resulting entire limit lies between $c$ and $1/2$ everywhere. At its global infimum, attained after a further space-time translation by compactness, (3) gives $0\ge2H-4H^2$. The limit is therefore $1/2$. The right assertion follows from (7) at each translated time with unchanged constant. Moreover $a_c>0$ by the **explicit** lower barrier of §3 at $\delta=0$: for every fixed $y\ge0$ it gives $e^{\lambda y}H\ge\epsilon(y+1/4+e^{-y}/20)$.

Any two such limits agree. If the supremum of the ratio of the first to the second were $m>1$, (8) and compactness on time translates give a contact at a finite point after translation. But $mH_2$ has nonnegative residual $(m^2-m)A(H_2)^2$. The strong minimum principle for the difference would force equality throughout earlier times, contrary to the left limit. Interchanging them proves uniqueness. Applying this to time translates proves stationarity. Write the resulting universal critical profile as $H_*(y)$. Thus $H_0\to H_*$ on compact sets with derivatives.

We will need
$$
                       A(H_*)\ge0 .\tag{9}
$$
For $l>0$, $H_*(y)/H_*(y+l)$ tends to one and $e^{\lambda l}$ at the two ends. A supremum above $e^{2l}$ would be an interior contact with a multiple greater than one, excluded exactly as above. Differentiate $H_*(y+l)\ge e^{-2l}H_*(y)$ at $l=0$.

## 5. The excess at the outer edge is fixed

Fix any finite $S$. All subsequent estimates through $t\le t^0(\delta)+S$ may depend on it. For $\delta/r\le\kappa$ the comparison (2) with $\delta'=\kappa r(t)$ at the **same observation time** yields, for $t\ge1$,
$$
  h_\delta\le C\min(x,1),\qquad h_\delta/x\le C e^y\quad(y\le-1).
 \tag{10}
$$
Indeed on the left use the positive plateau for $D_{\delta'}$ and $D_0\le x^2/2$. On $y\ge0$ use $D_{\delta'}\ge-C\delta'P$ and
$D_0/(\delta' x)\le C(1+y)e^{-(\lambda-1)y}$; on the intervening strip use the same lower bound and $D_0\le x^2/2$.

The time between $\delta/r=\kappa$ and $t^0+S$, if positive, is bounded. Starting at that stop $t_a$, a lower barrier is
$$
        -C\delta P-C^2\delta^2(t-t_a).
$$
Its residual is $C^2\delta^2(w^2-1)\le0$; compare by (4). Hence, without any assumption about loss, for late times through this horizon
$$
 0\le E_\delta(t,y):=h_\delta(x,t)/x\le C_S\quad (y\ge0),
 \quad |H_\delta|\le C_S[(1+y)e^{-\lambda y}+e^{-y}]
                        \quad(y\ge0).
 \tag{11}
$$
For the short extension use $\delta/r$ bounded above and below. On any fixed finite $y$-strip $H_\delta$ remains bounded there as well, by the same barrier. During the early stage (4) and $D_\delta\le D_0$ bound $H_\delta$ also all the way to the left.

First keep $x>0$ fixed and take any sequences $\delta\to0,\ t\to\infty,\ t\le t^0+S$. Then
$$
                h_\delta(x,t)\longrightarrow aP(x),\qquad
                a=N_*/P_\infty>0 .
 \tag{12}
$$
Indeed
$$
  (h_\delta)_t=x^2(h_\delta)_{xx}+
            (B-(D_0)_x-(D_\delta)_x)(h_\delta)_x .
$$
At fixed positive energies the subtracted derivatives tend to zero locally uniformly by (11), (4) and interior estimates. The bounds apply also on every fixed time window by enlarging $S$. For the right endpoint, on $x\ge X_0$ for sufficiently large fixed $X_0$, drift is at least $x^2-2x$ by nonnegativity of the densities. The function $N_*(1-e^{-(x-X_0)/4})$ is thus a stationary lower barrier, below $h_\delta(x,0)=Q(x/2)$ by the exponential tail and $X_0$ large. At the left endpoint (11) gives $h_\delta\le C_S x$ in the limit for every fixed $x>0$. Any ancient limit on translated times $s\le0$ therefore solves $h_s=\mathcal L h$ with the two limiting values uniformly in its entire past. It is $aP$: a positive supremum or negative infimum of the difference would be realized at an interior spatial point after a time translation and compactness, contradicting the strong maximum principle and the two endpoint values. This proves (12).

We need the common limit at the **inner** right end, with $y$ large but fixed before sending $\delta$ to zero. Put
$$
  d_\delta=X-2-A(H_0)-A(H_\delta).
$$
In moving variables,
$$
 (E_\delta)_t=(E_\delta)_{yy}+
       (1-R'+d_\delta)(E_\delta)_y+d_\delta E_\delta .
 \tag{13}
$$
For $y\ge2,\ x\le1$, late in the stated horizon,
$$
 |d_\delta|\le C_S(x^2+e^{-\gamma y})
$$
by (11) and interior estimates. Fix a large $Y$ and small $x_b>0$. On the moving strip $Y\le y\le\log(x_b/r)$ the drift $p=1-R'+d_\delta\ge p_0>0$ for these choices, since $1-v>0$. Treat $d_\delta E_\delta$ as a bounded source. At the right boundary $|E_\delta-a|\le\varepsilon$ for $x_b$ sufficiently small, then $t$ sufficiently large and $\delta$ sufficiently small by (12) and $P(x_b)/x_b\to1$. Start the comparison at a fixed such time $t_b$ with nonempty strip.

For $0<\eta<\min(\gamma,p_0)$, $0<\omega<\eta(p_0-\eta)$, an upper barrier for both signs of $E_\delta-a$ is
$$
 \varepsilon+C_S'\big[e^{-\eta(y-Y)}+x_b^2-x^2\big]
      +C_b e^{-\omega(t-t_b)-\eta(y-Y)} .
$$
Indeed the operator $\partial_t-\partial_{yy}-p\partial_y$ on the first exponential gives $\eta(p-\eta)$ times itself and on $-x^2$ gives $(2R'+4+2p)x^2$. Take $C_S'$ independent of $x_b,\varepsilon$ for the source and left edge, then $C_b$ finite for the initial strip. Consequently for fixed $y\ge Y$
$$
 \limsup_{\delta\to0,\ t\to\infty,\ t\le t^0+S}
      |E_\delta(t,y)-a|\le C_S'e^{-\eta(y-Y)} .
 \tag{14}
$$
Here $t_b,C_b$ are kept fixed until taking the time limit, then $x_b,\varepsilon\downarrow0$. This uniform matching is essential because a bound by a constant multiple alone would leave a translation ambiguity.

## 6. Uniqueness and ordering before the loss window

Take $s=t-t^0(\delta)$. Choose $s_0<0$ so $e^{v s_0}<\kappa/2$, decreasing it further if necessary. On bounded $s$-intervals,
$$
 \delta/r(t^0+s)\to e^{v s}.
$$
For $s\le s_0$, along subsequences we therefore have ancient limits
$$
 H_\delta(t^0+s,y)\to H(s,y),\quad E_\delta(t^0+s,y)\to E(s,y),\qquad
 H=H_*-e^{v s-y}E .
 \tag{15}
$$
Convergence is local with derivatives by (3) and (13), or the identity in (15). The equation for $H$ is (3) with $X=2,R'=v$. Uniformly in this past, $E$ is bounded, tends to zero at the left by (10), and to $a$ at the right by (14). Also $H\to1/2,\ H_y\to0$ uniformly at the left by the translated-infimum proof in §4 using (4). This argument only requires compactness on backward time windows, including for sequences ending at the terminal time. In particular for **any** sequence of early observations with $t\to\infty,\ \delta/r(t)\le\kappa,\ y\to-\infty$, (4) throughout its past gives $H_\delta(t,y)\to1/2$ by the same proof.

For two such limits the difference $j=E_1-E_2$ solves
$$
 j_s=j_{yy}+(1-v-A_1-A_2)j_y-(A_1+A_2)j,\quad A_i=A(H_i).
 \tag{16}
$$
This follows by differencing (3) for $H_1,H_2$ and dividing out $e^{vs-y}$. Far to the left both $A_i$ are positive. Elsewhere
$$
                  A_i\ge -C e^{v s}.
$$
Indeed (9) and (15) give this by the interior derivative estimate for $H_i-H_*$ on $y\ge-Y_1$, for any fixed $Y_1$, where $|H_i-H_*|\le C e^{v s}$ even in a unit neighborhood. All coefficients are uniformly bounded there. Now $j\to0$ **uniformly in space** as $s\to-\infty$. Otherwise shift to times tending to minus infinity. By the uniform tails, a nonzero discrepancy occurs on a compact spatial interval. The translated functions subconverge on compact sets to a bounded entire solution of (16) with both $A_i=A(H_*)\ge0$ and uniform zero tails. Such a solution vanishes: a positive supremum of either sign can be attained by further time translation and contradicts the strong maximum principle. Finally the maximum principle in (16) from $s'$ to $s$ gives growth at most $\exp(\int_{s'}^s 2C e^{v u}du)$, uniformly bounded as $s'\to-\infty$. This proves uniqueness and hence convergence in (15).

For $s_1<s_2\le s_0$ we have
$$
                  H(s_1,y)> H(s_2,y) \qquad(y\in\mathbb R).
 \tag{17}
$$
Indeed use a common observation time $t\to\infty$ with excesses $r(t-s_i)$. The second excess is larger, giving weak order by (2). This order holds also for the two time translates on all earlier times. Equality at an interior point would propagate backward by the strong comparison principle, impossible by (14)–(15) since $a>0$. This is strict order only at finite points, with no claimed uniform gap at the left endpoint.

## 7. Transfer to the first loss time

Suppose the bounded centered times in (5) have subsequential limits $c_1<c_2$ along excesses $\delta_{1,j},\delta_{2,j}\to0$. Choose $s_1<s_2\le s_0$ below both limits with $s_2-s_1<c_2-c_1$, and take
$$
                c_1-s_1<U<c_2-s_2.
$$
Suppress $j$. Set $t_i=t^0(\delta_i)+s_i,\ h_i=r(t_i)$ (here $h_i$ denotes a length), and
$$
 F_i(u,z)=D_{\delta_i}(h_i z,t_i+u)/h_i^2,\quad 0\le u\le U .
$$
Then
$$
 (F_i)_u=z^2(F_i)_{zz}+B_i(F_i)_z-(F_i)_z^2,\qquad
 B_i=z[X(h_i z)-2],\qquad (F_i)_z\le z .
 \tag{18}
$$
At fixed large $Z$, (4), (14) imply
$$
 \lim_{Z\to\infty}\limsup_{j\to\infty}\sup_{0\le u\le U}
       |F_i(u,Z)/Z+a e^{v s_i}|=0.
 \tag{19}
$$
Indeed $y=\log Z+R(t_i+u)-R(t_i)$ lies between $\log Z$ and $\log Z+C_U$. Apply the strip bound preceding (14) uniformly on this interval. The critical term $Z H_0$ is $O_U((1+\log Z)Z^{1-\lambda})$ and the other term is $-(\delta_i/h_i)E_{\delta_i}$. This also holds **after** onset by (11).

We now arrange comparison on $[0,Z]$. At $u=0$, by (15) and (17),
$F_i(0,z)/z^2\to H(s_i,\log z)$ locally uniformly for $z>0$. The first limit is strictly larger. For $z$ sufficiently small the first ratio is positive uniformly by the plateau, and the limits of both ratios tend to $1/2$. Choose $m_0$ strictly between 1 and $e^{v(s_2-s_1)}$. Fix $Z$ sufficiently large for (19) to give $F_2(u,Z)<m F_1(u,Z)$ for every $1\le m\le m_0$ and all large $j$. On this fixed interval choose $1<m\le m_0$ sufficiently close to one so
$$
           H(s_2,\log z)< m H(s_1,\log z)\quad(0<z\le Z).
$$
This is possible by positivity for small $z$ and compactness elsewhere. Importantly, for this **fixed** $m$ we also have $F_2(0,z)\le m F_1(0,z)$ on the whole interval for large $j$. A violating sequence either stays away from zero along a subsequence or tends to zero. The former contradicts compact convergence, the latter the early left limit of §6 and $m>1$.

Here is the comparison in spite of the two slightly different drifts. Let
$$
 d_j=\sup_{0<z\le Z} |B_1-B_2|/z\longrightarrow0,\qquad
 V=mF_1+\alpha(u) z^2 .
$$
In the residual for (18) with drift $B_2$, writing $p=(F_1)_z$, the terms are
$$
 m(m-1)p^2+m(B_1-B_2+4\alpha z)p+
 z^2[\alpha'-2\alpha-2\alpha B_2/z+4\alpha^2].
$$
Completing the square bounds this below by
$z^2[\alpha'-4\alpha-C_m(d_j^2+\alpha^2)]$
for large $j$. Take $\alpha=(d_j+1/j)e^{6u}$, small on the fixed finite interval. This makes $V$ a supersolution. Section 2 applies since the drift for the difference is bounded below by $-Cz$ from (18), even if a derivative becomes very negative. Passing to $z=0$ gives
$$
                 F_2(U,0)\le m F_1(U,0).
$$
The left side is zero and the right side strictly negative by the choices of $U,c_1,c_2$, continuity and monotonicity of the mass. This contradiction proves $t_\delta-t^0(\delta)\to c\in\mathbb R$.

Finally $L=v(t^0+T_0)+b\log(t^0+T_0)$ and $L/(t^0+T_0)\to v$, so $C_*=v(c-T_0)+b\log v$. The auxiliary $T_0$ is fixed throughout. The theorem concerns the given initial family and the specified definition of loss.

## Sources

- [Z] X. Zhang and Z. Cui, [The photon loss clock near criticality](https://github.com/DelicateNorman/photon-loss-clock/blob/b5771708a5deb9caf8da31d0fc95ac7589052237/proof.md), [proposal #10930](https://github.com/OpenRSI-Foundation/physics-commons/issues/10930). The cumulative variable, clock scaling, two barriers and trigger in §§2–3 here come from this work. Their bounded remainder is the starting point.
- [K] J. Ballew, G. Iyer, C. D. Levermore, H. Liu and R. L. Pego, [Global Dynamics and Photon Loss in the Kompaneets Equation](https://arxiv.org/abs/2208.09755v1). [Author-hosted text](https://faculty.sites.iastate.edu/hliu/files/inline-files/Kompaneets22.pdf), in particular the loss formula in Proposition 2.9.
- [N] J. Nolen, J.-M. Roquejoffre and L. Ryzhik, [Convergence to a single wave in the Fisher-KPP equation](https://arxiv.org/abs/1604.02994v2). Context for the leading edge. We do not apply an autonomous front theorem to (1).
