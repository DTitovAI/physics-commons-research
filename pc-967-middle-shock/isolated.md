# A locally invertible shock up to every subcritical time

Here is a strengthening on the closed interval $[0,1]$. It avoids an identically singular shock matching problem. The determinant is nonzero at every time before blowup, but it has no uniform positive lower bound as $t\uparrow1$. We do not claim viscous stability.

## A curved outgoing wave

Keep the notation of [the main theorem](proof.md). On the right put
$Z(y)=y^3,\ H(y)=M y^3+3y^4/4$, so that $H'=(M+y)Z'$. Write $D=z-Z(y)$ and use the transverse potential

$$
 V(y,z)=My^2/2+y^3/6+H(y)D+
 \int_0^y H(w)Z'(w)\,dw-MD^2/2-D^3/6.
$$

In the full flux potential replace $\Phi$ by
$\widetilde\Phi=\Phi+S(v)(V-V_0)$,
where $V_0=My^2/2+y^3/6-Mz^2/2-z^3/6$. This is polynomial. $V-V_0$ has order at least four at $(0,0)$, so all axis tests through order three are unchanged. The left end plane is unchanged. The right end plane has transverse potential $V$ and still has first flux $1/2$ and middle eigenvalue $-1$ because $S'=S''=0$ there.

At $z=Z(y)$ the transverse gradient is $(My+y^2/2,H(y))$. Its derivative along the curve is $(M+y)(1,Z'(y))$, so this is a third-family simple wave with speed $M+y$. Define $W(h)$ near zero by

$$
 M W+W^2/2=H(-h),\qquad W(0)=0 .
$$

The small root is smooth, $W=O(h^3)$, $W'=O(h^2)$. The new stationary pair is

$$
 L_h=(1,h,W(h)),\qquad R_h=(-1,-h,Z(-h)).
$$

Both fluxes equal $(1/2,-Mh+h^2/2,H(-h))$. The strict entropy inequality at zero persists by continuity. The entire divided-branch proof in Section 3 applies: at $h=0$ neither the graph nor the linearization has changed, and at $v=-1$ the prescribed pair satisfies the equation with $P=(h,(W(h)-Z(-h))/2)$ and $\sigma=0$. This gives strict Liu admissibility, not only a local speed comparison.

With unnormalized columns the absolute one-dimensional matching determinant is

$$
 \left|\det\big(e_y,R_h-L_h,(0,1,Z'(-h))\big)\right|=2|Z'(-h)|=6h^2 .
$$

The vectors used are precisely the two outgoing eigenvectors. Nonzero determinant gives local invertibility of the linearized matching in outgoing strengths and speed. It does not give a uniform estimate as $h\to0$.

## An incoming signal of finite variation

For $0\le t<1$ set $l=1-t$ and

$$
 g(t)=\varepsilon l(2+\sin(1/l)),\qquad w(t)=W(g(t)).
$$

Here $0<g\le3\varepsilon l$ and $l|g'|\le4\varepsilon$. Put $g(1)=0$ and $w(t)=0$ for $t\ge1$. Then $|w'|\le C\varepsilon^3 l$ before the splice and $w$ is $C^1$ there. In particular the incoming trace is of finite variation.

On the left take $v=1$ and construct the outgoing $y$ by
$x=(-M+g(\tau))(t-\tau)$ as before, filling the region to the left of the first ray with the constant $g(0)$. On the right use $v=-1$, $y$ the negative reflection of the left $y$, and $z=Z(y)$. This is the simple wave above. The outer edges are continuous, so do not create singular measures.

On the left simultaneously add the incoming component $z=w(\tau)$ with

$$
 x=(M+w(\tau))(t-\tau),\qquad t\le\tau<\infty.
$$

For $0\le t\le1$ this is strictly decreasing from zero to $-\infty$ in $\tau$. Its derivative is $-(M+w)+(t-\tau)w'$, uniformly negative for small $\varepsilon$ since $w'$ vanishes beyond one. This defines a classical solution of $z_t+(M+z)z_x=0$ on the open left side. The two left scalar equations decouple exactly. At $t=0$ the outgoing components on both half-lines are constants and the incoming component on the left has variation $\int_0^1|w'|\,dt$. This specifies bounded BV initial data independently of any limiting procedure. The unique stationary jump of the constructed profile has the two prescribed traces, with nonzero determinant for all $t<1$.

The same characteristic and bounded convergence arguments prove local $L^1$ continuity up to time one, compact range, the distributional equations, entropy inequality, and bounded variation on each closed subcritical interval. On each side the $y$-component alone has variation $\int_0^t|g'|$. Substitution $u=1/(1-t)$ gives

$$
 \int_0^t|g'(\tau)|\,d\tau
 =\varepsilon\int_1^{1/(1-t)}
       \left|\frac{\cos u}{u}-\frac{2+\sin u}{u^2}\right|du
 =\frac{2\varepsilon}{\pi}\log\frac1{1-t}+O(1).
$$

This lower bound diverges. The other components add at most bounded variation since $|Z'(g)g'|\le C\varepsilon^3 l$ and $w$ has the same derivative bound. Thus the total variation has leading coefficient $4\varepsilon/\pi$. Taking the trace at time one gives an actual infinite-variation profile. No scalar continuation on the curved right wave is assumed after characteristics cross. The global continuation in the first example uses straight scalar lines.
