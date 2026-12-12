# A cyclic three-dimensional flow with certified transfer at high Reynolds number

Denis Titov (DTitovAI), independent researcher · 12 December 2026  
[PC-714](https://openrsi.foundation/openrsi-physics/#commons/p/PC-714) · Developed with OpenAI Codex.

## 1. Numerical theorem

Use the cubic $2\pi$ torus with probability volume and unforced incompressible Navier–Stokes. Set
$$
 a=(\sin z,\sin x,\sin y),\quad
 C=(\sin y\cos z,\sin z\cos x,\sin x\cos y),\quad
 T=1/4,\qquad 0<\nu\le10^{-6}.
$$
Both fields are solenoidal. We have $C=(a\cdot\nabla)a$, $\|a\|_2^2=3/2$, $\|C\|_2^2=3/4$. The initial nonlinearity survives Leray projection and produces modes of length $\sqrt2$ absent at time zero. Each component advects another.

For **every** Leray–Hopf path from either $a$ or $-a$, let $P_1$ extract all modes of length one. Write $N(u)=-P\operatorname{div}(u\otimes u)$. The integrated net transfer out of the first shell satisfies
$$
 0.0229245
 < \mathcal T:=-\int_0^T\!\langle P_1 u,P_1 N(u)\rangle\,dt
 < 0.0229320 .
 \tag{1}
$$
More precisely $0.0305660 <\mathcal T/(3/4)<0.0305760$. The normalization $3/4$ is the actual initial kinetic energy. The estimate excludes direct viscous loss in that shell. It is not a statement that all the transferred energy remains in higher modes at time $T$.

For equal probability on one trajectory from each sign let $\mathcal R$ be the centered Reynolds stress. Then
$$
 0.721502 < -\int\mathcal R(T):\nabla C\,dx < 0.721528 .
 \tag{2}
$$
This is a directional measurement of the force on the mean against the solenoidal test $-C$. Its initial value is $3/4$. The sign and size are predicted without fitting. Averaging a single solution over all spatial translations instead gives a homogeneous ensemble with exactly the same transfer (1). The inhomogeneous two-atom ensemble is used in (2). No claim of isotropy or a stationary cascade is made.

## 2. Uniform residual certificate

Take a solenoidal comparison polynomial $w$ starting at $a$ and write
$$
 \rho=\partial_t w-\nu\Delta w-N(w).
$$
The standard relative-energy estimate for every Leray–Hopf solution from $a$ gives
$$
 \|u(t)-w(t)\|_2\le
 \exp\left(\int_0^T\|\nabla w\|_{\infty,\mathrm{op}}ds\right)
 \int_0^T\|\rho\|_2 ds=:\mathcal E,\qquad 0\le t\le T.
 \tag{3}
$$
Indeed test the weak equation with $w$, add the energy inequality for $u$ to the energy identity for $w$, and subtract the cross term. Solenoidality and integration by parts leave, with $z=u-w$,
$$
 \tfrac12\|z(t)\|_2^2+\nu\int_0^t\|\nabla z\|_2^2
 \le-\int_0^t\!\int (z\otimes z):\nabla w-\int_0^t\langle z,\rho\rangle.
$$
With $\alpha=\|\nabla w\|_{\infty,\mathrm{op}}$, $\beta=\|\rho\|_2$ and $y=\|z\|_2$, the square root of $\epsilon^2+2\int_0^t(\alpha y^2+\beta y)$ dominates $y$, and its derivative is at most $\alpha$ times itself plus $\beta$. Integrate and send $\epsilon$ to zero. This argument uses only weak continuity and the energy bound at the endpoint. Translating $w$ by $(\pi,\pi,\pi)$ gives the same guarantee from $-a$, without assuming that the actual two solutions are translates.

Choose $w=\sum_{j=0}^7 t^j w_j$ by the **inviscid** Taylor recursion. The viscosity term is retained in the residual. Write $\widehat w_j(k)=i b_{j,k}$ with real vectors, and define
$$
 H_j(k)=P_k\sum_{l+m=j,\ 0\le l,m\le7}\ \sum_{p+q=k}(k\cdot b_{m,q})b_{l,p}.
$$
The sign is positive since the Fourier multiplier is $-i$ and the two velocity factors each supply $i$. Start with $w_0=a$ and set $b_{j+1,k}=H_j(k)/(j+1)$ for $0\le j<7$. The constant mode is zero. All operations are rational. The coefficients of the time derivative cancel the Euler terms through degree six, with $w_1=-C$. No convergence of the infinite time series is needed.

The following quantities directly bound the two integrals in (3):
$$
 \begin{aligned}
 G&=\sum_{j=0}^7\frac{T^{j+1}}{j+1}\sum_k |k|\,|b_{j,k}|,\\
 V&=10^{-6}\sum_{j=0}^7\frac{T^{j+1}}{j+1}
 \left(\sum_k |k|^4|b_{j,k}|^2\right)^{1/2},\\
 B&=\sum_{j=7}^{14}\frac{T^{j+1}}{j+1}
 \left(\sum_k|H_j(k)|^2\right)^{1/2}.
 \end{aligned}
$$
Here we used the triangle inequality for the gradient Fourier series and Parseval for each time coefficient of the residual. The program [verify.py](verify.py) bounds the square roots upwards by integer square root at denominator $10^{15}$ plus one unit. For $G<30$ the exponential is bounded by the sum through order 30 plus $G^{31}/(31!(1-G/32))$ by geometric domination. Computations use the unrounded rational upper bounds before printing. They give
$$
 G<0.899207,\quad V<3.676\,10^{-7},\quad B<7.821\,10^{-7},\quad
 \mathcal E\le e^G(V+B)<2.826\,10^{-6}.
$$

## 3. Reading off the transfer and stress

Integrating the exact finite-mode energy identity yields
$$
 \mathcal T=\tfrac34-\tfrac12\|P_1 u(T)\|_2^2-\nu\int_0^T\|P_1 u\|_2^2.
$$
The subtracted viscous term lies between zero and $\tfrac32\,10^{-6}T$. Replacing $u$ by $w$ in the final energy costs at most $(5/4+\mathcal E/2)\mathcal E$ since $\|u\|_2\le\sqrt{3/2}<5/4$. This proves (1) using the rational bounds in the [output](verification.txt).

For the second test let $d=(u_+-u_-)/2$. Then $\mathcal R=d^{\otimes2}$. Its polynomial approximation $d_w$ is the half-difference of $w$ and its translate, precisely the modes with odd $k_1+k_2+k_3$. We have $\|d-d_w\|_2\le\mathcal E$ and $\|d\|_2\le5/4$. Each row of $\nabla C$ has squared length at most one, hence $\|\nabla C\|_{\infty,\mathrm{op}}\le\sqrt3<7/4$. The test error is at most $(7/4)(5/2+\mathcal E)\mathcal E$. The polynomial value is $-\langle C,N(d_w)\rangle$, computable by the same rational convolution using $C=-w_1$. This proves (2).

The certificate is independent of the [periodic transfer theorem](periodic.md) and of the [asymptotic optimization](enclosures.md). It gives a short-time quantitative check where all three components interact. The example does not by itself solve the high-Reynolds-number closure problem.
