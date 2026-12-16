# Surface-order charge fluctuations from an insertion identity

Use the notation of [the construction](proof.md). This proves Theorem B and records a finite-volume estimate. The Fourier convention uses wave vector $k$ and phase $e^{ik\cdot x}$, with unnormalized forward transform on Euclidean space.

## 1. A uniform second moment for the potential

In the canonical torus of side $L$ with $0<b_0\le n/V\le b$, we claim
$$
 \mathbb E_n\phi_X(0)^2\le C_{\beta,b_0,b}.                         \tag{9}
$$
Everything in this section is at finite volume, with $L$ large. Constants may depend on the fixed mollifier. Write $W=\eta*\phi_X$, using the smooth radial unit-mass mollifier of the construction. Its negative part has every fixed finite moment bounded uniformly by (5) and Jensen. Let $u=n/V>0$. Multiply $-\Delta W=4\pi(\eta*X-u)$ by $(W_+)^2$ and integrate. The left side gives $2\int W_+|\nabla W|^2\ge0$. Therefore
$$
 u\int (W_+)^2\le \sum_{p\in X}\int\eta(x-p)(W_+(x))^2\,dx.   \tag{10}
$$
For $|x-p|\le1$, positivity and boundedness of $\eta$ give
$$
 W_+(x)\le C\fint_{B_2(p)}(\phi_X)_+
 \le C\left(1+(\phi_{X-\delta_p}(p))_+
                +\fint_{B_2(p)}(\phi_X)_-\right).              \tag{11}
$$
Indeed $(\phi_X)_+=\phi_X+(\phi_X)_-$. The omitted particle's own Green function has bounded ball average. The remaining potential minus $(2\pi/3)((n-1)/V)|\cdot-p|^2$ is superharmonic on the ball, so its ball average is at most its central value. These statements also follow by integrating Newton's shell formula for the interior poles.

For densities in a compact subinterval of $(0,b]$, (10)–(11) suffice directly. The last term squared in (11), summed over $p$ and divided by $V$, has expectation bounded by
$$
 C\,\mathbb E_n[X(B_2(0))(\phi_X(0)_-)^2]\le C
$$
by Fubini, Jensen, stationarity, the local count second moment and (5). The particle term squared is bounded in particle average by the deletion identity. Dividing (10) by $uV$ proves the positive-part bound in this density range.

To pass from $W$ to $\phi_X$ use the compact correction $q_1=g-g*\eta$. As in (3),
$$
 \phi_X-W=q_1^{\rm per}*X-u\int q_1 .
$$
The function $q_1$ is supported in the unit ball and square integrable in dimension three. At a fixed location the square of the convolution is at most the local count times the sum of $q_1^2$ over the points there. Integrate the location and interchange the sum. The result is at most $\|q_1\|_2^2\sum_{p\in X}X(B_3(p))$. The expectation of this last sum is $O(V)$ by covering with $O(V)$ fixed cubes enlarged by three and using the local second moment. This proves (9) on each compact density interval. It applies to all sectors of Section 3. By local lower semicontinuity of the squared norm and disintegration, in (8) one can take $a$ with $\mathbb E_a\int_{[0,1]^3}\phi^2<\infty$. This also holds for $U=\phi-A$ by conditional Jensen and the spatial ergodic theorem.

## 2. Ball multiplier and upper bound

Put $Y=X-\rho\,dx$ in infinite volume, and $Y=X-u\,dx$ on the canonical torus. In either case $Y=-\Delta U/(4\pi)$ where on the torus use $U=\phi_X$. The unnormalized ball transform at $k\ne0$ is $4\pi(\sin(R|k|)-R|k|\cos(R|k|))/|k|^3$. Thus the normalized ball statistic $Y(B_R)/R$ corresponds on $U$ to the bounded multiplier
$$
 b(R|k|)=\frac{\sin(R|k|)}{R|k|}-\cos(R|k|),\qquad b(0)=0.
$$
Its absolute value is at most two. On the torus for $R<L/2$, average over the ball centre and apply Parseval. Stationarity and (9) give
$$
 {\rm Var}_n\,X(B_R)\le 4 C_{\beta,b_0,b} R^2.
$$
This canonical result needs neither the activity selection nor a limiting DLR assumption.

In infinite volume let $\mu$ be the finite power measure of the stationary real field $U$ with mass $\mathbb E_a U(0)^2$ in the convention $\mathbb E_a U(0)U(x)=\int e^{ik\cdot x}d\mu(k)$. To justify the spectral representation, local square integrability in expectation implies mean-square translation continuity by integration over a unit cube, stationarity and continuity of translations in $L^2$. The representative away from poles can be used at fixed points, which are almost surely not charged. Apply Bochner's theorem. There is no mass at zero since spatial averages of $U$ vanish also in mean square, by the mean ergodic theorem and (7). Applying the distributional Poisson equation gives
$$
 R^{-2}{\rm Var}_a X(B_R)=\int b(R|k|)^2\,d\mu(k).             \tag{12}
$$
In both versions use a mollified ball and then remove the mollifier. The multipliers are bounded and the counts converge in $L^2$ by the local count second moment and zero expected boundary count. This proves the upper bound. Dominated convergence also gives
$$
 \lim_{T\to\infty}\frac1T\int_0^T R^{-2}{\rm Var}_a X(B_R)\,dR
 =\frac12\mathbb E_a U(0)^2 ,                                \tag{13}
$$
since the Cesàro mean of $b(R|k|)^2$ tends to $1/2$ at each nonzero frequency.

## 3. Why the lower bound holds without radius averaging

A nonzero power measure alone does not give a lower bound along every sequence of radii. We show that $\mu$ has an absolutely continuous component with strictly positive density almost everywhere off zero. All expectations below refer to the selected infinite-volume state.

First $\lambda_X(0)=a e^{-\beta U_X(0)}$ from (8) is in $L^2$. Take two separated fixed concentric annuli, for example with radii in $(1,2)$ and $(3,4)$. The superharmonic mean inequality applied to $U_X-(2\pi\rho/3)|x|^2$ and Jensen give
$$
 \lambda_X(0)\le C_i\fint_{A_i}\lambda_X(x)\,dx .
$$
Multiply the inequalities. On separated annuli $e^{-\beta g(x-y)}$ is bounded below by a positive constant. Applying (8) twice and using the exact change of potential on insertion gives
$$
 \mathbb E\int_{A_1\times A_2}\lambda_X(x)\lambda_X(y)
                     e^{-\beta g(x-y)}\,dx\,dy
  = \mathbb E X(A_1)X(A_2)<\infty.
$$
This proves the assertion without any uniform exponential estimate on the square of the insertion density at finite volume.

Write $T=X-\lambda_X\,dx$. For bounded compactly supported tests $f,h$, (8) gives exactly
$$
 \mathbb E\,Y(f)\overline{T(h)}
 =\rho\int f(x)\overline{h(x)}\,dx .                         \tag{14}
$$
Indeed on deleting $x$ the statistic $Y(f)$ loses $f(x)$. All pairings are integrable by the second moments. Choose a real smooth compactly supported bump $\psi$ of nonzero integral. Smooth both stationary random measures by this bump. The two resulting centred fields have a positive semidefinite matrix of finite power measures, by applying Bochner to linear combinations and polarizing. Their off-diagonal measure is $\rho|\widehat\psi(k)|^2\,dk/(2\pi)^3$ by (14). Their first diagonal measure is
$$
 \frac{|k|^4}{(4\pi)^2}|\widehat\psi(k)|^2\,d\mu(k).
$$
The matrix of absolutely continuous densities is positive semidefinite almost everywhere by differentiation, so its first diagonal density cannot vanish where the off-diagonal density is nonzero. Here the Fourier transform of the nonzero bump is real analytic in real coordinates and vanishes on a Lebesgue-null set. This proves the spectral assertion.

On any fixed positive-width annulus separated from zero the absolutely continuous part has positive mass. In (12) retain just this part on that annulus. The sinc terms vanish uniformly as $R\to\infty$, and polar coordinates followed by the Riemann–Lebesgue lemma give half its mass in the limit of the remaining squared cosine integral. This proves the strict lower bound of Theorem B. It makes no assertion excluding an additional singular spectrum or an oscillating surface coefficient.
