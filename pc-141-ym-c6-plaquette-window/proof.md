# A joint scaling window for one SU(2) Wilson plaquette

**PC-141, YM-C6. Partial result.** Unit lattice spacing. The object is the original fixed spatial square, with the fundamental trace divided by two. The centers in its connected correlation are evaluated in the state being tested.

## Theorem

Use the isotropic Wilson weight $\exp(\beta\sum_p P_p)$ in four dimensions with $\beta=\beta_W=2b$, $P_p=\operatorname{ReTr}(U_p)/2$. At each fixed $b$ take any direct subsequential local limit of periodic rectangular boxes with all side lengths diverging, or almost any translation-ergodic component under the full translation group of such a limit. For the time translates of the 12 square let
$$
 C_b(t)=\operatorname{Cov}(P_0,P_t)=\int_{[0,1]}\lambda^t d\nu_\beta(\lambda).
$$
Let $\rho_\beta$ be the energy measure under $E=-\log\lambda$ including $+\infty$ for zero transfer eigenvalue. Set $N=\lfloor\beta^{1/7}\rfloor$ and $D=3/(2\pi^4)$. Constants below are uniform in these state choices. All estimates concern the infinite-volume state.

1. At integer lags $64\le t\le N$,
$$
 \left|t^8\beta^2 C_b(t)-D\right|\le C\left[t^{-2}+(t/N)^2\right].
$$
Thus the coefficient holds along every sequence with $t\to\infty$ and $t=o(\beta^{1/7})$.

2. For every fixed $0\le u<v<\infty$, as $n\to\infty$ through integers and $n=o(\beta^{1/7})$,
$$
 n^8\beta^2\rho_\beta([u/n,v/n])\longrightarrow D(v^8-u^8)/8!.
$$
For fixed $0<u<v<\infty$ the left side is bounded above and below by strictly positive constants already for $n\ge n_0(u,v)$ and $\beta\ge B(u,v)n^7$.

3. For all sufficiently large $b$, the spectral mass in some strictly positive finite energy interval is nonzero and
$$
 0\le m_P(b)=-\lim_{t\to\infty}t^{-1}\log C_b(t)\le C\beta^{-1/7}.
$$
Also $\beta\,\mathbb E(1-P_p)=3/4+O(\beta^{-4/7})$ for each face orientation.

**Limits of the conclusion.** No numerical onset for these asymptotics is supplied. The rate can still vanish at fixed $b$. In particular, the result leaves strict positivity in YM-C6 open. It does not construct an extremal periodic sequence, control the gap in every sector, identify the true scaling function, or settle the continuum problem.

## Proof in six parts

1. [Reflection, translation of Gaussian features and thin strips](1-reflection.md). A tilt of the retained one-link kernel costs a quadratic exponential. This gives a square-root length estimate in every finite moment.
2. [Curvature and differentiation in a common frame](2-curvature.md). Two differentiations along the same color leave the transported generators fixed. The resulting error in the scalar Hessian is quadratic in the frame deviation.
3. [A shell average and odd reflection](3-shell.md). A third difference controls the far tail of the inverse Laplacian. Reflection in one side of the square bounds the original average by that difference and a controlled rotation error.
4. [Exterior replacement at both ends](4-local.md). In pairings with distant tests a local action equals a constant plus a quadratic shell measurement up to a small error. Apply this identity separately on disjoint supports.
5. [The joint covariance](5-covariance.md). Compare the second and fourth moments on two radii. Compact support makes the projected cross term independent of the cutoff. The axial kernel fixes the coefficient.
6. [Moving spectral windows and the mass](6-spectrum.md). Tilt the measure before passing to its moments. Two independent consequences of the uniform correlation estimate give the same mass upper exponent.

See the [comparison and sources](README.md) and [checks and limitations](audit.md). The fixed-plaquette question and the ordered coefficient are prior work. The improvements concern the joint range, the rate bound and the moving-window law for the indicated states.
