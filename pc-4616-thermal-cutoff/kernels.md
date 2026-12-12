# A uniform density estimate with and without the work weight

Denis Titov · 12 December 2026 · Part I of [PC‑4616](README.md)

## 1. Finite-dimensional lemma

Let $x\in\mathbb R^n$ solve on $[0,T]$
$$
 dx=[B(x)+f(t)-D x]\,dt+\sqrt{2\theta D}\,dW,\qquad E(x)=|x|^2/2. \tag{1}
$$
Here $\theta>0$, $D$ is constant symmetric positive definite, $B$ is smooth with $\operatorname{div}B=0$ and $x\cdot B(x)=0$, and $f$ is continuous and deterministic. Write $d_*=\|D\|_{\rm op}$, $d_g=(\det D)^{1/n}$, $d_\Sigma=\operatorname{tr}D$ and assume $d_g\ge c_0 d_*$ with a fixed $c_0>0$. Let $h=1/d_*$ and $W_{st}^f=\int_s^t x_r\cdot f(r)\,dr$. Nonexplosion follows by applying Itô's formula to $E$ up to exit times, using the linear growth bound on its expected drift and then increasing the exit radii.

For a deterministic start $x_s=y$ define the two kernels on final velocity by
$$
 p_{st}(y,dz)=\Pr_y(x_t\in dz),\qquad
 q_{st}(y,dz)=\mathbb E_y\left[
 e^{(E(x_t)-E(y)-W_{st}^f)/\theta}\mathbf1_{\{x_t\in dz\}}\right].
$$
The second kernel is a weighted measure. It need not have mass one. For **all** $t-s\ge h$ both have Lebesgue densities satisfying
$$
 \boxed{\quad \max(\|p_{st}(y,\cdot)\|_\infty,
                    \|q_{st}(y,\cdot)\|_\infty)
                  \le(C/\theta)^{n/2}.\quad}                  \tag{2}
$$
Here $C$ depends only on $c_0$. In particular there is no factor exponential in elapsed time or in a Lipschitz constant of $B$. No assumption on the spectral gap at the lowest frequency is used.

## 2. The two evolution equations

First kill the process at the boundary of a ball of radius $R>|y|$. Work with zero Dirichlet data for the kernels throughout the proof on the ball. Set $A=\theta D$ and use the final variable $z$. The forward equation for $p$ is
$$
 \partial_t p=\operatorname{div}(A\nabla p)+(Dz-B(z)-f)\cdot\nabla p+d_\Sigma p .
$$
For $q$ first subtract the potential $z\cdot f(t)/\theta$ in this equation by the exponential work weight. Then conjugate the resulting forward operator by multiplication by $e^{E(z)/\theta}$. The derivative of the exponent is $z/\theta$. The two quadratic terms cancel because $A=\theta D$, the $B$ term vanishes by tangency and the remaining work term cancels the potential. Consequently
$$
 \partial_t q=\operatorname{div}(A\nabla q)+(-Dz-B(z)-f)\cdot\nabla q .    \tag{3}
$$
Both kernels start from a unit point mass. These equations follow also by the Itô product rule against compactly supported tests. On each ball the coefficients and potential are bounded, the diffusion is strictly elliptic, and the killed transition operator is the Dirichlet evolution by the usual backward Itô formula up to exit. One can take smooth initial densities first and then approximate the interior delta. All estimates below are independent of $R$.

For the ordinary kernel use conservation or loss of total mass and apply smoothing on the **last** time interval of length $h$. For the weighted kernel use smoothing on the **first** such interval and then the maximum principle for (3). This distinction avoids paying $e^{d_\Sigma(t-s)}$ over a macroscopic time.

## 3. Smoothing in a dimension that tends to infinity

We give the dependence on $n$ explicitly. For a Dirichlet function $v$ extend it by zero to $\mathbb R^n$. In Plancherel's formula split the Fourier integral where $\xi^T A\xi\le R_0^2$ and its complement. Since the volume of the unit ball is at most $(2\pi e/n)^{n/2}$ by integrating a Gaussian, with $Y=\|v\|_2^2$ and $M=\|v\|_1$,
$$
 Y\le \left(\frac{C_1 R_0^2}{n\theta d_g}\right)^{n/2} M^2+
       R_0^{-2}\int(\nabla v)^TA\nabla v .
$$
Choose $R_0$ to make the first term $Y/2$. Then with a numerical $c>0$
$$
 \int(\nabla v)^TA\nabla v
      \ge c n\theta d_g\,Y^{1+2/n}M^{-4/n}.                     \tag{4}
$$
A factor $n$ on the right is essential.

Apply (4) on a short interval of length $l$ to either forward equation or its time-reversed adjoint. In each case the drift has divergence $\pm d_\Sigma$, and the constant zeroth-order term is either zero or $d_\Sigma$. By the maximum principle for the dual and positivity, $\|v(t)\|_1\le e^{d_\Sigma l}\|v(0)\|_1$ for $0\le t\le l$. Integration by parts gives
$$
 Y'\le d_\Sigma Y-2\int(\nabla v)^TA\nabla v .
$$
Inserting the $L^1$ bound and putting $Z=e^{-d_\Sigma t}Y$ yields
$$
 Z'\le-2cn\theta d_g (e^{d_\Sigma l}\|v(0)\|_1)^{-4/n}Z^{1+2/n}.
$$
Integrating the derivative of $Z^{-2/n}$ and dropping the initial nonnegative term gives the $L^1$ to $L^2$ bound
$$
 \|v(l)\|_2\le e^{3d_\Sigma l/2}(4c\theta d_g l)^{-n/4}\|v(0)\|_1 .
$$
Use this on the first half of an interval of length $h$ and its adjoint on the second half. The product is bounded by $(C/\theta)^{n/2}$ since $d_\Sigma h\le n$ and $d_g h\ge c_0$. For nonautonomous $f$ the adjoint runs backwards through the prescribed coefficients and has the same bounds. Kernel continuity inside the ball gives the estimate at each starting point. Extending by the last-interval or first-interval argument gives (2) on the ball. The stopped positive measures increase to the target measures by nonexplosion. Their common density upper bound passes to the limit on all Borel sets.

## 4. A probability consequence

For $0<\delta<1$, $t-s\ge h$, condition on $\mathcal F_s$ and integrate $e^{-\delta E(z)/\theta}$ against the weighted kernel. For every $a\ge0$ this gives
$$
 \Pr\!\left((1-\delta)E(x_t)-E(x_s)-W_{st}^f>a
                      \mid\mathcal F_s\right)
 \le \left(\frac{2\pi C}{\delta}\right)^{n/2} e^{-a/\theta}.      \tag{5}
$$
The bound is useful even for a deterministic point at the initial time. The exponential tilt here estimates a possible gain of energy in excess of prescribed work. It does not bound the two terms of thermal injection and viscous loss separately by small quantities. Their cancellation is proved in [Part II](energy.md).
