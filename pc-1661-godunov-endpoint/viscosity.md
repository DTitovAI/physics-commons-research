# Direct strong convergence of the viscous PDE in the experiment

This verifies the target independently of small-data system theory and clarifies why taking viscosity to zero in the PDE gives a different answer from the endpoint numerical scheme. The argument uses the same change of variables as [the margin estimate](margin.md).

Take the step in [Section 1](proof.md), $b>f'(L)$ with $b\le1$, and add $\nu\partial_{xx}$ to both equations. Set $C=f(L)-sL=f(R)-sR$, $G(u)=f(u)-su-C$. Strict convexity gives $G<0$ between its simple zeros $R,L$. Integrating $P'=G(P)$ from $P(0)=(L+R)/2$ gives a decreasing profile on the line converging exponentially to $L$ on the left and $R$ on the right. Thus $P((x-st)/\nu)$ is an exact viscous shock and its distance from the step at $st$ is $O(\nu)$ in $L^1$.

By scalar parabolic comparison, the viscous Riemann solution $u^\nu$ takes values in $[R,L]$. Its $L^1$ distance from the viscous shock is bounded by the initial distance $O(\nu)$. For clarity, the scalar difference $D$ solves $D_t+(aD)_x=\nu D_{xx}$ with bounded secant $a$. The scalar Kato inequality $\partial_t|D|+\partial_x(a|D|)\le\nu\partial_{xx}|D|$ follows by smooth convex approximation of absolute value away from initial time. Integrate with weights $\exp(-\epsilon\sqrt{1+x^2})$, whose first and second derivatives are bounded by $(2\epsilon+\epsilon^2)$ times the weight. Take the initial trace for fixed weight, apply Gronwall and let $\epsilon\downarrow0$. This proves the asserted contraction, since the initial difference is integrable. Consequently

$$
 \sup_t \|u^\nu(t)-u^0(\,\cdot-st)\|_1=O(\nu),\qquad
 \sup_t \|G(u^\nu(t))\|_1=O(\nu),
$$

where $u^0$ here denotes the initial step. For $z^\nu=v^\nu+u^\nu/(b-s)$,

$$
 z^\nu_t+bz^\nu_x-\nu z^\nu_{xx}
     =-\partial_x G(u^\nu)/(b-s).
$$

The heat kernel at time $\nu a$ has derivative of $L^1$ norm $1/\sqrt{\pi\nu a}$. Duhamel's formula therefore bounds the difference from free drift and diffusion of $u^0/(b-s)$ by $O(\sqrt{\nu t})$ in $L^1$. Diffusion of the step itself costs $O(\sqrt{\nu t})$ by integrating the mean absolute translation against the heat kernel. Subtracting $u^\nu/(b-s)$ gives

$$
 \left\|v^\nu(t)-\frac{\delta}{b-s}\mathbf1_{st<x<bt}\right\|_1
 \le C_{L,R,b}\,(\nu+\sqrt{\nu t}).
$$

This proves strong convergence of the common-viscosity Riemann solutions on every finite time interval, including at $b=1$. The negative conclusion for the truncated small data already follows from failure of local compactness of the discrete approximations.
