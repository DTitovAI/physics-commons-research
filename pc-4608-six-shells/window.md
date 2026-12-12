# Finite records under the stated Gaussian drive

PC‑4608 · Extension of the [low-shell test](threshold.md)

The stationary identities are statements about averages. A finite stochastic record does not satisfy them exactly. This note gives two checks under diagonal homogeneous Gaussian forcing of the prescribed intensities. Use real orthonormal sines and cosines, one pair per pair of opposite wavevectors, each real coordinate driven with coefficient $\sqrt{2 I_k}$. Thus the two real coordinates together have the same injection and total power as the two complex coefficients. Assume Itô solutions for which the identities below hold.

## 1. An interval for the realized dissipation

Over a deterministic duration $T$ write $V_k$ for the **time** average of the squared Fourier amplitudes, and set
$$
 d_k=\alpha{\bf1}_S+\nu n,\quad
 X=\sum d_k V_k,\quad Y=\sum a_n d_k V_k,\quad R=Y-rX,
 \qquad e=\nu\sum n V_k .
$$
The notation in this note is local. Let $E(t)=\|\theta(t)\|_2^2/2$ and $H(t)=\|\Lambda^{-1/2}\theta(t)\|_2^2/2$. With $\Delta$ denoting final minus initial and $c_k=a_n-r$, the two Itô identities are
$$
 X=x_0+M_1/T,\qquad R=y_0+M_c/T,\qquad
 x_0=1-\Delta E/T,\quad y_0=-\Delta(H-rE)/T .
$$
For $j=1,c$ the corresponding continuous local martingale starts at zero and has quadratic variation $2T\sum I_k j_k^2 V_k$. Indeed in real coordinates the integrands are $\sqrt{2 I_k}j_k\theta_k$. The same expressions with summed squares hold in complex coordinates. In particular no independence between the two martingales is assumed.

Choose $K\ge3$, $\lambda>0$ and $0<\delta<1$ before examining the trajectory. Let $Z=\sum_{k\ne0}\exp(-n/9)$,
$$
 P_j=\sum_{0<|k|\le K}I_k j_k^2 V_k,\qquad C=\frac{\exp(-K^2/9)}{Z\nu K^2},
 \qquad h=\log(4/\delta)/(\lambda T),\qquad \lambda C<1 .
$$
The tail of each quadratic variation divided by $2T$ is at most $CX$ since $|j_k|\le1$. Markov's inequality on the nonnegative exponential local martingales with exponents $\pm\lambda M_j-\lambda^2\langle M_j\rangle/2$ and a union bound give, simultaneously with probability at least $1-\delta$,
$$
 |M_j|/T\le\lambda(P_j+CX)+h,\qquad j=1,c .
$$
The exponential expectations are at most one by localization and Fatou's lemma. In particular, with the same probability,
$$
 X_-=\max\{0,(x_0-\lambda P_1-h)/(1+\lambda C)\}\le X
 \le X_+=(x_0+\lambda P_1+h)/(1-\lambda C),\quad
 |R-y_0|\le \lambda(P_c+CX_+)+h .                              \tag{6}
$$
The cost of omitting high modes need not blow up as $\nu$ shrinks. For $\nu<e^{-1}$ one may take $K=3\sqrt{\log(1/\nu)}$, giving $C=1/(Z K^2)$.

Use $b,W$ of (5) calculated on this record, provided the observed low power is positive. With $b>Wq$, set
$$
 g_u(x,y)=x-\frac{(r-u)x+y}{b-Wu},\qquad u=0,q .
$$
Then $g_0(X,R)\le e\le g_q(X,R)$ follows directly from
$ b(X-e)\le Y\le b(X-e)+q[X-W(X-e)]$.
Thus minimize $g_0$ and maximize $g_q$ over the four corners of the rectangle (6). Intersect with $[0,X_+]$ and, if calibrated low powers are available, also with $[X_- -\alpha\sum_S V_k,X_+-\alpha\sum_S V_k]$. If the shape condition fails, retain only those latter constraints. An empty interval indicates a failed check. With only upper bounds on $P_j$ the construction remains valid using those bounds. Endpoint information on $E,H$ is required, or deterministic error intervals for it.

This bound concerns the dissipation of this trajectory over its observation interval. It is not a confidence interval for a stationary expectation without further control of sampling or mixing. No data from the published simulations are assumed to meet that further condition.

## 2. A strict constraint from direct stochastic forcing

Unlike the relaxation in the main note, the actual law cannot make selected forced modes exactly empty. Here is a quantitative version. Return to stationary expected powers. Put $s=\sum_{|k|>3} D_k$, $M=10+s/(10\nu)$, so $\mathbb E\|\theta\|_2^2\le M$. Each real normalized coordinate $x$ with squared frequency $n$ obeys
$$
 dx=B\,dt+\sqrt{2I_k}\,dW,\qquad
 \mathbb E|B|\le d_k\sqrt M+\sqrt{2n}M=:L_n .
$$
For the nonlinear drift move the gradient onto the normalized sine or cosine and use Cauchy–Schwarz and $\|u\|_2=\|\theta\|_2$. Stationarity applied to $\cos(tx)$ for a scalar test frequency $t>0$ yields $t I_k\mathbb E\cos(tx)\le L_n$. Since $\mathbb E\cos(tx)\ge1-t^2\mathbb E x^2/2$, taking $t^2=2/(3\mathbb E x^2)$ gives
$$
 \mathbb E x^2\ge 8 I_k^2/(27 L_n^2).
$$
Zero variance itself is impossible by sending $t$ to infinity. Summing any finite selection gives strict improvements over the two balance extreme examples. For example take the trial cap $M_*=10.1$ and $L_{10}^*=10\sqrt{10.1}+\sqrt{20}\,10.1$. For $0<\nu\le1$, either $s\ge\nu$ or the true $M$ is less than $10.1$ and the bound on all eight real coordinates at $n=10$ gives
$$
 s\ge\nu \min\{1,\ 640 (e^{-10/9}/Z)^2/[27(L_{10}^*)^2]\}.
$$
Here $10.1$ is used only as a trial upper bound in the second case. This explicitly excludes a purely low-supported dissipative spectrum, but is only order $\nu$ and does not prove anomalous dissipation.
