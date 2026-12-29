# What the incoming wake can rule out

Use the assumptions and notation of [the wake proof](wake.md) at $t=s_k$. Set $C_*=\sqrt{8\pi \mathrm e}$ with $\mathrm e=\exp(1)$. The largest absolute value on either side of (6) is $\mathcal E/(C_*T(x))$.

## A. A maximum-principle test

For each closed interval $J$ strictly inside the gap $0<x<d_+$, the section suprema of the two signs satisfy
$$
\sup_{y\in\mathbb R}(\omega_k)_\pm(x,y)
\longrightarrow \frac{\mathcal E}{C_* T(x)}
\quad\text{in }L^2(J,dx).
\tag{19}
$$
Here the subscript on $\omega_k$ emphasizes the approximating curls at the pair scale.

First, the whole-line one-dimensional Sobolev estimate $\|f\|_\infty^2\le2\|f\|_2\|f'\|_2$, integrated in $x$, upgrades (6) and (11) to convergence in $L^2_xL^\infty_Y$ of the cut-off profiles. Thus the suprema of their two signs converge as claimed.

We must check that large values farther along the same vertical lines cannot dominate this conclusion. At bounded $|y|$ away from the axis and $x\in J$, the limiting stream is separated from zero and the limit has zero curl in the irrotational gap considered here. This latter fact follows for a strictly separated pair by its support. By (U8) of [the uniform construction](../followup/uniform.md), the approximating curls are bounded in $H^1$ on slightly larger compact rectangles there. Local strong $L^2$ convergence to zero and the vertical Sobolev inequality show that the squared suprema away from the central strip on those rectangles tend to zero in integral.

For the tails let $L$ be large and fixed. By (4) of [the section argument](gate.md), applied at scales much larger than $s_k$, $|\psi_k(x,y)|\ge (B/2)|y|$ on $x\in J$, $|y|\ge L$ for all large $k$ provided $L$ was chosen sufficiently large. Otherwise take a sequence with $|y|\to\infty$ and use (4) at the resulting radii. By (U8), with a cutoff one for $|\psi_k|\ge BL/2$, vanishing for $|\psi_k|< BL/4$ and derivative bounded by $C/L$,
$$
\int_{\{x\in J,\ |y|\ge L\}}|\nabla\omega_k|^2\le C/L^2 .
$$
One can first truncate the cutoff at a still larger stream value and pass by Fatou. On a half-line the squared supremum is bounded by twice the product of the $L^2$ norms of the function and its derivative. The uniform global enstrophy bound therefore gives a bound $C/L$ on the integral over $J$ of the squared tail suprema. This proves (19).

Suppose the limiting profile has a region of positive area with curl $m_0>0$ strictly downstream of this gap. For every $x\in J$, the supremum of the positive part to the right of $x$ is bounded by its supremum on that section by (1) and decay of the approximating curl at infinity for each fixed $k$. Weak convergence tested on the region downstream forces the section supremum to be at least $m_0-o(1)$. The negative sign works the same way. Thus if the gap ends at $d_+$, monotonicity of $T$ gives the necessary inequality
$$
C_* m_0 T(d_+-)\le\mathcal E.
\tag{20}
$$
For general downstream regions one may take the essential supremum of either sign. This last limit is taken only after the gap estimates on each fixed compact subinterval.

## B. Test on the axially translated symmetric pair

For this comparison take the setting of [Section 6 of the chain note](../followup/chain.md). In the unit-impulse coordinates let $D$ now denote the **horizontal** extent of the upper patch $\Omega$ in the direction of the translation, $A_p=|\Omega|$, $m$ the velocity multiplier and $l$ the spatial dilation. Use the pair symmetry and let $X>D$ be the distance of the observation origin from the center along the axis in patch coordinates. The lab speed on the axis is
$$
U(z)=\pi^{-1}\int_\Omega\frac{y_2}{(z-y_1)^2+y_2^2}\,dy.
$$
It decreases for $z>D$, and $0<U(z)<W$ there by the strict positivity of the moving-frame gap speed (the harmonic and Hopf argument of the section note). The gap ends at $l(X-D)$. The required amplitude and travel integral are
$$
m_0=m/l,\qquad T(d_+-)=ml\int_D^X (W-U(z))\,dz .
$$
Consequently (20) requires
$$
\mathcal E\ge C_*m^2\int_D^X(W-U(z))\,dz .
\tag{21}
$$

**Comparison with the independent power test.** Put $\rho=U(X)/W\in(0,1)$. With $a=(1-\rho)b$ and $P=F\cdot b$, the physical power identity gives $\nu\mathcal E=(1-\rho)P$. The previous two-scale lower bound $\rho P\ge 2\nu m^2 A_p$ gives
$$
\mathcal E\ge 2m^2 A_p\,\frac{W-U(X)}{U(X)} .
\tag{22}
$$
But the scalar kernel satisfies $y_2/((X-y_1)^2+y_2^2)\le1/(2(X-D))$. Therefore the right side of (22) is at least
$$
4\pi m^2 (X-D)(W-U(X))
\ \ge\ 4\pi m^2\int_D^X(W-U(z))\,dz.
$$
Since $4\pi>\sqrt{8\pi\mathrm e}$, (22) already implies (21) with room to spare. Thus the maximum of the ordinary incoming wake cannot, by itself, disprove this displaced downstream scenario. This comparison is analytic. It makes no prediction of how much of the incoming wake actually enters either closed orbit region.

