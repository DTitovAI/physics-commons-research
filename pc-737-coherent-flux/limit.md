# How far can the positive stretching estimate go?

This sharpness check is about a **static majorant**, not evolution. Fix $0<\gamma\le1/3$. Consider smooth compactly supported divergence-free fields with a common bound on the sine of the angle by $K |x-y|^\gamma$. Put $f=|w|$, $M=\|w\|_2$, $Z=\|\nabla w\|_2$ and

$$
 J_\gamma(w)=\iint f(x)^2 f(y)|x-y|^{-3+\gamma}\,dy\,dx .
$$

At $\gamma=1/3$ the [main proof](proof.md) gives $J_\gamma\le C_* M^2 Z$. **For every smaller positive exponent this bound fails for the entire class**, even allowing a fixed multiple of $M^3$ on the right. Also the power $5/3$ in the ball estimate (2) cannot be increased at $\gamma=1/3$. This does not prove that a smaller exponent fails to imply regularity. The actual signed tensor contraction can be much smaller than its positive estimate.

## A smooth closed tube

Take $0<\epsilon<1/8$, $a=\epsilon^{1-\gamma}$, $p=1/(1-\gamma)$ and use arclength angle $s$ on the unit circle modulo $2\pi$. Let
$$
 h(s)=\big(a^2+4\sin^2(s/2)\big)^{p/2}.
$$
If $d(s)$ is the distance to $0$ on the circle, then $h\asymp(a+d(s))^p$ and
$|h'|\lesssim h^\gamma,\ |h''|\lesssim h^{2\gamma-1}$ by differentiation. All implicit constants are uniform in $\epsilon$ at fixed $\gamma$.

Use the embedding, with $|\xi|<1$,
$$
 X(s,\xi)=(10+h(s)\xi_1)e_r(s)+h(s)\xi_2 e_3,\qquad
 J=(10+h(s)\xi_1)h(s)^2 .
$$
Here $e_r=(\cos s,\sin s,0)$, $e_\theta=e_r'$ and $J$ is the absolute Jacobian. The distance to the axis is uniformly bounded above and below. Choose a smooth cutoff $\chi$ equal to one for $|\xi|\le1/2$, nonnegative and supported inside $|\xi|<3/4$. Set
$$
 w(X)=\frac{\chi(\xi)}{J}\partial_s X,\quad
 \partial_s X=(10+h\xi_1)e_\theta+h'(\xi_1 e_r+\xi_2 e_3).
$$
Extend by zero. It is smooth. Testing against a gradient gives $\int\chi(\xi)\partial_s(\varphi(X))\,ds\,d\xi=0$ by periodicity. Such fields really can be initial curls on $\mathbb R^3$: take $u=\operatorname{curl}(-\Delta)^{-1}w$. The low-frequency $|\zeta|^{-1}$ velocity multiplier is locally square integrable against bounded Fourier data in three dimensions, and higher frequencies present no difficulty.

## Uniform coherence

At a nonzero point use the direction representative
$$
 V=e_\theta+\frac{h'}{10+h\xi_1}(\xi_1 e_r+\xi_2e_3),\qquad 1\le |V|\le C .
$$
For a pair of points let $D$ be physical distance. Angular separation and the distance between the two physical transverse coordinates $h\xi$ are at most $C D$. It suffices to treat $D\le1$. Write $m=\min(h(s),h(s'))$. If $D\ge c m$ for a fixed small $c$, both widths are $O(D)$ by Lipschitz continuity. Each transverse term is then $O(D^\gamma)$.

If $D<c m$, choose $c$ small enough that along the short arc both widths and all intermediate widths are comparable to $m$. Then $|\xi-\xi'|\lesssim D/m$, and the mean value estimate for $h'$ gives
$$
 |V-V'|\lesssim D+D m^{2\gamma-1}+D m^{\gamma-1}\lesssim D^\gamma .
$$
Normalizing preserves this estimate. This proves the required uniform sine bound.

## Quantitative obstruction

Throughout the tube $|w|\lesssim h^{-2}$ and on the inner half it is comparable to $h^{-2}$. The gradient is $O(h^{-3})$: differentiating the coefficient and tangent in transverse coordinates costs at most $C/h$, while at fixed label the terms from $h'/h$ and $h''$ are also at most $C/h$. In converting to physical derivatives the angular derivative at fixed physical transverse position adds $-(h'/h)\xi\cdot\partial_\xi$, with uniformly bounded metric factors. Therefore
$$
 M^2\asymp\int h^{-2}\,ds\asymp\epsilon^{-1-\gamma},
 \qquad Z^2\lesssim\int h^{-4}\,ds\lesssim\epsilon^{-3-\gamma}.
$$
The last powers follow by rescaling $s$ by $a$ near zero.

On $|s|\le a/2$ the width is comparable to $\epsilon$. Integrate over $x$ there with $|\xi|\le1/4$ (volume comparable to $a\epsilon^2$). For each such $x$, take $y$ at angular distance at most $\epsilon/10$ and with label of norm at most $1/4$ (volume comparable to $\epsilon^3$). Their distance is at most $C\epsilon$ and both magnitudes are at least $c\epsilon^{-2}$. Hence
$$
 J_\gamma\gtrsim a\epsilon^2\epsilon^3\epsilon^{-6}\epsilon^{-3+\gamma}
 =\epsilon^{-3},\qquad
 M^2 Z+M^3\lesssim\epsilon^{-(5+3\gamma)/2}.
$$
The ratio grows without bound if $\gamma<1/3$. At $\gamma=1/3$ a ball of radius $C\epsilon$ centered at the narrow section captures at least $c\epsilon$ mass just by taking $|s|\le\epsilon/10$, $|\xi|\le1/4$. After division by $M$ this is at least $c\epsilon^{5/3}$. Thus the gain in (2) is sharp in its stated class. No singular solution is constructed.
