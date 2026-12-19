# A diffusion profile fitted to the moving trace

Use the notation in [the main proof](proof.md). All constants are independent of the smooth perturbation within the small ball. Restrict the left endpoint $X$ to a fixed sufficiently small interval about 1. Write $d=R_\infty$, $h=e^{-H}$, $\tau=1+t$ and
$$
 T= -h^{-1}\partial_x(hD\partial_x),\qquad
 {\cal L}=\partial_{tt}+2U\partial_{tx}+(1+U')\partial_t+T .
$$
Denote the initial norm bound by $\varepsilon\le1$. In particular $|M|\le\varepsilon$. We construct $Z$ tending to $M$ at spatial infinity, with
$$
 \begin{split}
 \|Z_t\|_2 &\le C\varepsilon\tau^{-3/4},\qquad
 \|Z_x\|_\infty+\|Z_{xx}\|_\infty\le C\varepsilon\tau^{-1/2},\\
 \|Z_{xt}\|_\infty+\sup_{x\ {\rm near}\ 1}|Z_t|&\le C\varepsilon\tau^{-3/2},\\
 \|F\|_2&\le C\varepsilon\tau^{-5/4},
 \quad F=-{\cal L}Z+\partial_x(Z_x^2/2). \tag{P1}
 \end{split}
$$
The $L^2$ norms may extend all the way down to the fixed left end of the extended steady profile. We also need a boundary error smaller than order $\tau^{-1}$.

## Construction

Let
$$
 Y(x)=d h_\infty\left(1+\int_1^x\frac{dr}{h(r)D(r)}\right),\qquad
 k=\frac{M}{\sqrt{\pi d\tau}},\qquad Y_1=Y(1).
$$
Then $TY=0,\ Y'_1=Y_1=d h_\infty,\ Y'=1+O(x^{-3}),\ Y''=O(x^{-4})$. In particular $Y=x+O(1)$ at infinity and is positive in our domain. Write $G=-\int_1^xR$, $B_0=2U^2-R$ and $c_2=(B_0-G)''(1)/2$. The two functions agree to first order at 1. Choose a bounded solution $V$ of
$$
 TV=Y'Y'',\qquad
 V(1)-V'(1)=(Y'_1-Y''_1)Y_1/2-c_2Y_1^2/4 . \tag{P2}
$$
Indeed take $V'(x)=(hD)^{-1}\int_x^\infty h Y'Y''$ and choose the additive constant. Then $V'=O(x^{-3})$, $V''=O(x^{-4})$. The numerical coefficients here can also be checked directly: $D'(1)=-6,\ Y''_1=7Y_1,\ R''(1)=150,\ c_2=-10$, so the required difference is $-Y_1^2/2$.

For a smooth cutoff $\chi=1$ up through 2, zero from 3 onwards, put
$$
 Z=Z_0+Z_2=M\,\operatorname{erf}\left(\frac{Y(x)}{2\sqrt{d\tau}}\right)
       + k^2 V(x)\chi(x/\sqrt\tau).
$$
The additive constant in $V$ is important at the boundary, while the cutoff prevents a time-dependent constant tail in the primitive.

## Interior error

For $Z_0=Q(t,Y)$, $Q_t=d Q_{YY}$ and $Q_Y=k e^{-Y^2/(4d\tau)}$. Thus the parabolic mismatch is $(d-D(Y')^2)Q_{YY}$. Its norm is $O(\varepsilon\tau^{-3/2})$ by the coefficient decay and $|Q_{YY}|\le C\varepsilon\tau^{-3/2}(1+x)$. The terms $U'Z_{0t}, U Z_{0tx}$ have the same bound, and the Gaussian change of variables gives $\|Z_{0tt}\|_2\le C\varepsilon\tau^{-7/4}$. The leading quadratic term satisfies
$$
 \|Z_{0x}Z_{0xx}-k^2Y'Y''\|_2\le C\varepsilon^2\tau^{-5/4}.
$$
Indeed the term with $Q_YQ_{YY}$ has this order by Gaussian scaling. The remaining difference is bounded pointwise by $C\varepsilon^2\tau^{-2}(1+x)^2 |Y''|$.

On the cutoff annulus $x\asymp\sqrt\tau$, differentiating the cutoff costs $\tau^{-1/2}$ in space and $\tau^{-1}$ in time. Hence $\|{\cal L}Z_2-k^2Y'Y''\|_2\le C\varepsilon^2\tau^{-7/4}$, using also the $x^{-4}$ bound on the omitted tail and $U=O(x^{-4})$ there. For example, $\partial_t(k^2)$ times the cut-off bounded $V$ has size $O(\varepsilon^2\tau^{-2})$ over length $O(\sqrt\tau)$. Both spatial derivatives of $Z_2$ of orders one and two have $L^2$ and supremum norms $O(\varepsilon^2\tau^{-1})$. The mixed nonlinear terms are bounded in $L^2$ by $C\varepsilon^3\tau^{-3/2}$ using the suprema for $Z_0$. These estimates and direct differentiation give (P1).

## Boundary cancellation

Here and in the energy proof a subscript $b$ denotes evaluation at $X(t)$ **after** partial differentiation. Put $p=\eta-Z$. Then $p_b=G(X)-Z(t,X)$ and, with $\xi=X-1$,
$$
 |\xi|\le C(|p_b|+|k|),\qquad
 \xi=-\tfrac12(p_b+kY_1)+O(\xi^2+|k\xi|+k^2+|k|/\tau).
$$
Use $(\eta_x)_b=B(X,(\eta_t)_b)$ from the main proof. Its derivative in the second argument at $(1,0)$ is 2. If
$$
 |\xi|+|p_b|+|(p_t)_b|+\varepsilon\tau^{-1/2}\le C_0\delta\tau^{-1/2}
$$
for sufficiently small $\delta$, we have
$$
 (p_x)_b=p_b+2(p_t)_b+e,\qquad
 |e|\le C\delta\tau^{-1/2}(|p_b|+|(p_t)_b|)+C\varepsilon\tau^{-3/2}. \tag{P3}
$$
To verify the potentially borderline term expand $B_0(X)-G(X)+Z(t,X)-Z_x(t,X)$. Up to an error $O(|\xi|^3+|k|\xi^2+k^2|\xi|+|k|/\tau)$ it is
$$
 c_2\xi^2+k(Y'_1-Y''_1)\xi+k^2(V(1)-V'(1)).
$$
Substituting $\xi=-kY_1/2$ kills it by (P2). The substitution error is bounded by the right side of (P3) by the preceding expansion for $\xi$. The remaining dependence on the second argument of $B$ obeys that same bound after subtracting $2(p_t)_b$, because $Z_t$ is $O(\varepsilon\tau^{-3/2})$ at the boundary. This verifies the cancellation without evaluating the solution outside the fluid.
