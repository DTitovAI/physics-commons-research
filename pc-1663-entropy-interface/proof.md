# Companion A. Instant loss of boundedness at a sharp expansion threshold

**PC-1663 · Denis Titov, Independent researcher**

This appendix studies a second system with stronger smoothness and coupling properties, under a stronger initial convention. The [main counterexample](main.md) is self-contained and uses only an interior entropy inequality.

## 1. Claim and Cauchy convention

The universal existence assertion in the [public question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1663) has a negative answer under its pointwise structural hypotheses and the usual entropy Cauchy convention.

**Theorem 1.** There is a real analytic, globally Lipschitz flux $F$ on $\mathbb R^3$ with three simple real characteristic speeds and an entropy with positive definite Hessian at every state. All three fields are genuinely nonlinear. The matrices $DF$ have no common proper nonzero invariant subspace. There are bounded compactly supported BV data admitting no bounded entropy solution on **any** positive time strip. More precisely, for this system consider the left and right states

$$
 Y_-=(0,-A,0),\qquad Y_+=(0,A,0),\qquad A\ge0.
$$

* If $A<\log 2$, the Riemann problem has a unique bounded entropy solution, among arbitrary bounded competitors. Its largest first component is $-\log(2e^{-A}-1)$.
* If $A\ge\log 2$, even having just these two one-sided averaged initial limits at one point precludes a locally bounded entropy solution near that initial point. This permits compact support, infinite variation and transverse excitation arbitrarily close to the jump.

Here the Cauchy formulations of $Y_t+F(Y)_x=0$ and $\eta_t+q_x\le0$ include the initial terms $Y_0$ and $\eta(Y_0)$. Thus the test integral of $Y\phi_t+F\phi_x$ plus the initial integral is zero, and the corresponding integral for $(\eta,q)$ is nonnegative for $\phi\ge0$. For purposes of exclusion it also suffices to require local strong $L^1$ attainment and the two interior relations. Boundedness then supplies both initial terms by a time cutoff. In particular this covers the time continuity in [Bressan, Definition 2.2](https://arxiv.org/pdf/2310.16707) for the compactly supported counterexample. We use just one specified entropy. A definition prescribing only a distributional trace of the conserved quantities while allowing a wholly uncontrolled initial entropy layer would require a separate argument.

The Hessian has no uniform positive lower bound on the whole state space, and two speeds approach one another at infinity. Neither degeneration occurs at any finite state. The conclusion concerns the universal question on the card. The specific non-isentropic Euler problem and existence assuming a compact invariant region remain separate matters.

## 2. A fixed flux on all states

Write $Y=(v,u,z)$. Define

$$
 c(v)=\frac1{1+e^v},\quad h(v)=\log(1+e^{-v}),\quad
 p(v)=h(v)-c(v),\quad e(v)=\int_v^\infty p(w)\,dw.
$$

Thus $h=-\log(1-c)$, $h'=-c$, $p>0$, $p'=-c^2$, $p''=2c^2(1-c)>0$ and $e''=c^2$. The integral converges since $p=O(c^2)$ at $+\infty$. Let $g(0)=g'(0)=0$, $g''(z)=3+\tfrac12\tanh z$ and set

$$
 \varepsilon=10^{-6},\qquad
 \eta=e(v)+u^2/2+g(z)+\varepsilon c(v)^2\tanh^2 z,
 \qquad
 M=\begin{pmatrix}0&-1&0\\-1&0&0\\0&0&1\end{pmatrix}.
$$

With $W=\nabla\eta$ and $H=D^2\eta$ use

$$
 F=MW=(-u,P,\eta_z),\qquad
 P=-\eta_v=p(v)+2\varepsilon c^2(1-c)\tanh^2 z\ \ge p(v),
 \qquad q=\tfrac12 W^T M W.
$$

Analyticity holds on all of $\mathbb R^3$. By symmetry $Dq=W^T DF$. The plane $z=0$ carries the ordinary two-equation wave dynamics. The full system can exchange signals in both directions between this block and the third field. No reduction is imposed on a prospective solution.

### Pointwise structure

Put $\alpha=c^2(1-c)$, $w=\tanh z$, $\delta=1-w^2$ and $(d,b,k)=(\eta_{vv},\eta_{vz},\eta_{zz})$. Then

$$
 |d-c^2|\le4\varepsilon\alpha,\quad |b|\le4\varepsilon\alpha\delta,
 \quad |k-(3+w/2)|\le4\varepsilon c^2\delta.
$$

Indeed $(c^2)'=-2\alpha$, $(c^2)''=2\alpha(2-3c)$, $(w^2)'=2w\delta$, $(w^2)''=2(1-3w^2)\delta$. In particular $d>|b|$, $k>|b|$, $0<H\le4I$, and $\|DF\|\le4$. The characteristic polynomial is

$$
 \det(\lambda I-MH)=(\lambda^2-d)(\lambda-k)-b^2.
$$

Its signs at $-3/2,0,3/2,+\infty$ are respectively $-,+,-,+$. The largest root is at least $k>2.49$. For either small root take the eigenvector $r=(1,-\lambda,b/(\lambda-k))$, and for the largest root take $r=(b/(\lambda^2-d),-\lambda b/(\lambda^2-d),1)$. The small third or first component in these formulas is at most $5\varepsilon\alpha\delta$ in modulus.

For completeness the symmetric pencil $Hr=\lambda M r$ gives, by differentiating along $r$ and multiplying by $r^T$,

$$
 D\lambda[r] = \lambda D^3\eta[r,r,r]/(r^THr).
$$

Here $|\eta_{vvv}+2\alpha|\le62\varepsilon\alpha$, $|\eta_{vvz}|,|\eta_{vzz}|\le8\varepsilon\alpha\delta$ and $|\eta_{zzz}-\delta/2|\le40\varepsilon c^2\delta$. These follow by one more differentiation, using $(c^2)'''=\alpha(-8+30c-24c^2)$ and $(w^2)'''=\delta(-16w+24w^3)$. Hence the cubic is negative on each small-root vector and positive on the third. In the first case the three terms involving $r_z$ have combined magnitude below $10^{-4}\alpha$, and in the second the three involving $r_v$ are below $10^{-4}\delta$. Every eigenvalue is nonzero.

At $z=0$ the matrices are block diagonal with diagonal blocks $\left(\begin{smallmatrix}0&-1\\-c^2&0\end{smallmatrix}\right)$ and $3+2\varepsilon c^2$. The spectral projection onto the last axis is a polynomial of any one such matrix. Thus a common invariant subspace splits along the plane and axis. The planar blocks have no common eigenline as $c$ varies. Neither the axis nor the plane is invariant for the Jacobian at $b\ne0$. This proves the asserted linear irreducibility.

## 3. Comparison without a bound on the inverse Hessian

For a locally Lipschitz comparison $R(t,x)$ write

$$
 D=\eta(Y)-\eta(R)-W(R)\cdot(Y-R),\qquad
 Q=q(Y)-q(R)-W(R)\cdot(F(Y)-F(R)).
$$

Then $D\ge0$, with equality only at $Y=R$, and

$$
 Q=\tfrac12(W(Y)-W(R))^TM(W(Y)-W(R)),\qquad |Q|\le4D. \tag{1}
$$

Indeed as a function of $Y$ the nonnegative $D$ has Hessian bounded by $4I$. Its value at $Y-\nabla_Y D/4$ is at most $D-|\nabla_Y D|^2/8$, proving (1) since $M$ is orthogonal. This estimate is uniform even for comparisons taking arbitrarily large values.

Subtracting the conservation laws tested against $W(R)$ from the entropy inequality gives

$$
 D_t+Q_x\le -W(R)_t\cdot(Y-R)-W(R)_x\cdot(F(Y)-F(R)). \tag{2}
$$

The chain rule cancels terms differentiating $\eta(R)$ and $q(R)$. Lipschitz multipliers on compact sets follow by smoothing, with convergence of derivatives in local $L^1$. When $R$ is an exact solution the right side equals

$$
 - W(R)_x\cdot\big(F(Y)-F(R)-DF(R)(Y-R)\big)
$$

because $H DF=H M H$ is symmetric. For $R=(V,U,0)$ this becomes

$$
 -U_x\big(P(v,z)-p(V)-p'(V)(v-V)\big)\le0\quad\text{if }U_x\ge0. \tag{3}
$$

Indeed the first flux is linear, the third comparing entropy variable vanishes, $P_z(V,0)=0$ and $P(v,z)\ge p(v)$ with $p$ convex. Formula (3) applies to unrestricted three-component $Y$.

If the right side of (2) is at most $S\ge0$, integration over a backward cone gives

$$
 \int_{-r}^{r}D(t,x)\,dx
 \le \int_{|x|<r+4t}D(0,x)\,dx+
 \int_0^t\int_{|x|<r+4(t-s)} S(s,x)\,dx\,ds. \tag{4}
$$

For example, test with a smoothed increasing step of $r+4(t-s)-|x|$ and a time cutoff. The slope term has sign by $-4D-\operatorname{sgn}(x)Q\le0$. Pass first at Lebesgue times and rational radii, then at all radii by continuity of the integrals. The cone need only fit in the domain of the competitor. If $R$ is singular at the initial vertex, use $R(s+\sigma,x)$ first, $\sigma>0$, and then send $\sigma\downarrow0$ along a sequence. Each comparison below is bounded at fixed truncation, has the indicated step trace, and the integrated source bound holds uniformly in $\sigma$. This proves (4) using just the two initial weak formulations.

## 4. Exact fans below threshold and test fans above it

Let $A>0$. For $L>0$ put $\kappa=c(L)$, $d_L=A-h(0)+h(L)$ and $\xi=x/t$. Use choices with $d_L\ge0$. Set $R=(V,U,0)$ by

$$
 (V,U)=
 \begin{cases}
 (0,A\operatorname{sgn}\xi),& |\xi|\ge1/2,\\
 (\log((1-|\xi|)/|\xi|),\ \operatorname{sgn}\xi\,[A-h(0)+h(V)]),
           &\kappa<|\xi|<1/2,\\
 (L,d_L\,\xi/\kappa),&|\xi|\le\kappa.
 \end{cases} \tag{5}
$$

The two entries in the middle line are evaluated in order. The pieces match continuously. They are Lipschitz on strips separated from $t=0$. In the open fans $c(V)=|\xi|$, $U'=-\xi V'$ where primes here differentiate in $\xi$, $U'\ge0$, and the two equations $-\xi V'-U'=0$, $-\xi U'+p'(V)V'=0$ hold. The third equation holds identically there.

For $0<A<h(0)$ choose $h(L)=h(0)-A$. The central region is constant, so (5) solves the equations and the entropy equality. Its step trace is strong locally. Equation (4) with zero source makes every bounded competitor coincide with it. At $A=0$ use the constant state.

For $A\ge h(0)$ use arbitrarily large $L$. The central strip is now only a test profile. Suppose $|v|,|u|,|z|\le K$ locally, with $K\ge1$ and $L>K$. On this strip (2) reads

$$
 -U_t(u-U)-U_x\big(P(v,z)-p(L)\big)\le |U_t|(K+A).
$$

Here $U_x\ge0$, $p(v)\ge p(L)$ and $P\ge p$. As $|U_t|\le A/t$ and the strip has width $2\kappa t$, the integral of this upper bound per unit time is at most $2A(K+A)\kappa$. This remains true with the time shift. Everywhere else (3) applies. There are no interface measures in (2) because the comparison is continuous for positive times.

## 5. Exclusion of every bounded competitor

By translation take the initial point to be zero. Write $Y_*(x)=Y_\pm$ on $\{\pm x>0\}$. Take $r=t$ in (4). If $\int_{-s}^s|Y_0-Y_*|\,dx=o(s)$, the initial relative term on $(-5t,5t)$ is $o(t)$ since the datum is bounded. Consequently

$$
 \int_{-t}^{t}D(t,x)\,dx \le o(t)+2A(K+A)c(L)t. \tag{6}
$$

The initial term is independent of $L$. On the positive band

$$
 c(K+2)t\le x\le c(K+1)t
$$

and for $L>K+2$, the first comparison coordinate belongs to $[K+1,K+2]$ and $|U|\le A$. The relative entropy is bounded below by a fixed $m>0$ for all $Y$ in the box $[-K,K]^3$, by strict convexity and compactness. In fact one can use

$$
 m=\tfrac14 c(K+2)^2
$$

since along the entire segment $H\ge\tfrac12 c(K+2)^2 I$ by Section 2, and the first coordinates differ by at least one. Dividing (6) by $t$ and sending $t\downarrow0$ at good times yields

$$
 0<m[c(K+1)-c(K+2)]\le 2A(K+A)c(L).
$$

Sending $L\to\infty$ contradicts this inequality. This argument also gives an explicit, strictly positive minimum initial error for any trial bound $K$, by retaining the initial integral in (6) and taking the lower limit after division by $t$.

For a single counterexample take $A=\log 2$ and cut the step off to zero outside $[-1,1]$. One may instead add, for $0<|x|<1$, a third component $|x|^{1/2}\sin(1/|x|)$, setting it to zero elsewhere. The averaged error is $o(s)$ and the variation diverges by the consecutive alternating extrema of the sine factor. The mixed derivatives of the flux are then nonzero on sets of positive measure in every initial neighborhood. This completes the proof.
