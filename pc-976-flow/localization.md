# A second derivation and a local observable

This checks [Part II, §3](rigidity.md) without using the cubic expansion (10) or the elliptic comparison (12). It also identifies a high-frequency part of the Hessian **away from Euclidean data**. Use the normalization of [Part I](proof.md) with initial time zero. Fix any smooth initial $v<1$, and let $u,N$ denote its scalar-flat continuation and adjoint. In a coordinate disc put $g_n=\phi\cos(n x^1)$ and $q=|dx^1|^2_{g_0}/h_0$ as in Part II. Then
$$
 \lim_{n\to\infty}-8\pi n^2 D^2\mathcal M_0(v)[g_n,g_n]
 =\int\frac{u(0)\,A_0N(0)}{2q}\,\phi^2\,d\mu_0 . \tag{18}
$$
The convergence can be differentiated once along any fixed smooth finite-parameter curve of data in $v<1$. No sign of $A_0N(0)$ is assumed.

## 1. Exact Hessian

Let $b$ be the first variation in the direction $g$ and $c$ the second. Equation (5) gives the equation for $b$. Since $a=u^2$, the equation for $c$ is
$$
 h\dot c=-\kappa c-A(a c)-2A(u^3 b^2),\qquad c(0)=0 .
$$
Pair against $N$ with weight $e^t dm_t$ as in (6) and take the terminal limit to get
$$
 -8\pi D^2\mathcal M_0(v)[g,g]
 =2\int_0^\infty e^t\int u^3 (A N)b^2\,d\mu_t\,dt. \tag{19}
$$
Here $c$ is the true derivative, without the factor $1/2$. The weight has uniform smooth spatial bounds, with $N-1=O(e^{-t})$ in each fixed spatial norm. Indeed the estimate of Part I, §3 first gives this in the uniform norm. Apply reversed-time interior estimates to $N-1$, whose forcing is $O(e^{-t})$, with the limiting continuation available on all later intervals. Its parameter derivative also has this decay. To see this, take a difference quotient of the backward equations. The forcing is the difference quotient of $a$ times $A N/h$, of size $O(e^{-t})$. The terminal value at infinity is zero for each fixed quotient step. The comparison bound integrated back from infinity and interior estimates are uniform in this step. Subsequential limits are unique by backward comparison. This proves differentiability and, by the same compactness argument, continuity of the derivative.

## 2. Local principal rate

For $g=g_n$ and $t=\lambda/n^2$, the principal diffusion coefficient of the first variation is $a/h$. On a bounded $\lambda$ interval the leading profile is now
$$
 b(\lambda/n^2)=\phi \exp(-\lambda a(0)q)\cos(n x^1)+O(n^{-1})
$$
in $L^2$, including one data derivative. Here and below a data derivative refers to changing the base point $v$, keeping the direction $g_n$ fixed.

For details, put $b$ and a small fixed multiple of its data derivative into a triangular two-component system. The upper and lower diagonal equations have the same principal diffusion $a\Delta_{g_t}/h$. The only off-diagonal principal term is that small multiple times $(\partial_{\rm data}a)\Delta_{g_t}/h$. Choose the multiple so the symmetric principal matrix stays uniformly positive. All coefficients and their spatial derivatives are bounded. The energy estimates of Part II, §2, now summed across components, apply both forward and to its adjoint on unit intervals. In particular the evolution is bounded in $L^2$ there. Insert the displayed profile and its derivative into the system. Both residuals are $O(n)$ in $L^2$ on the short interval, by the cancellation of the second-order terms, including their data derivatives. The initial errors vanish. Duhamel gives the asserted error.

For $0<t\le1$, the same two-component estimate and the $H^{-2}$ size of the initial vector $(g_n,0)$ bound both norms by $C\min(1,n^{-2}/t)$. For $t\ge1$ both are bounded by $C n^{-2}e^{-t}$. Indeed smoothing to any fixed order at time 1 costs $C n^{-2}$. The scalar first equation has diffusion $a/h$, bounded drift, and potential $(\Delta a-\kappa(1+a))/h=-1+O(e^{-t})$. Apply comparison and interior estimates to it. The derivative equation then has additional forcing $O(n^{-2}e^{-2t})$ since every positive data derivative of $a$ decays. This proves the long-time estimate.

In (19) substitute $\lambda=n^2t$. After multiplication by $n^2$, the part $t\ge1$ is $O(n^{-2})$ and the rest has majorant $C\min(1,\lambda^{-2})$, also for one derivative. The cosine square averages to $1/2$ and the integral of the squared exponential is $1/(2a(0)q)$. Thus $u^3/a=u$ gives (18).

## 3. Independent recovery of the geometric test

At the Euclidean data $u=N=1$, (19) and polarization identify the negative Hessian times $8\pi$ with $L_0$ from (9). Equivalently (6) gives $D N(0)[f]=-L_0 f$ at these data, where the derivative here varies the initial deficit. Now differentiate (18) at zero. If the entire third variation vanishes, the left side vanishes for every choice of $\phi$. The right side is
$$
 \int \frac{\kappa_0 f-A_0 L_0 f}{2q}\,\phi^2\,d\mu_0 .
$$
This yields exactly $A_0 L_0 f=\kappa_0 f$ as in (15). The sign and factor of two agree since the coefficient of $\eta^2$ in a cubic evaluated at $f+\eta g$ is half the corresponding third derivative in $(f,g,g)$. The commutation argument in Part II, §4 then applies.

As a normalization check, on a round unit sphere $A_0N(0)=p(0)$ and $u(0)p(0)=1$. The right side of (18) is independent of the base data, as required by Chen's exact quadratic formula.
