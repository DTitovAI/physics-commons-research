# Internal adversarial review of PC-14991

**Scope.** The target quantifies over periodic Baker components and all finite boundary points up to a harmonic null set. The proof uses positive limiting step. It allows singular Denjoy–Wolff points, arbitrary degree, both signs of horizontal drift, and arbitrary period. It does not settle the separate existence question for all doubly parabolic domains.

## Can the interior limit coexist with wandering normalized boundary values?

For arbitrary sequences of analytic maps, convergence on compacta gives no such boundary conclusion. Check the extra hypothesis of §2 directly. A boundary observation at time $n+1$ is a measurable function of the observation at time $n$ since boundary composition holds and both coordinate changes are bijections of the boundary. The countably many exceptional null sets can be discarded simultaneously. This direction of inclusion is needed for Lévy's downward theorem.

Here is an independent way to recover the conclusion without selecting a Taylor order. For $u\in\mathbb D$ let $P_u(\zeta)=(1-|u|^2)/|\zeta-u|^2$. Then
$$
 \mathbb E[P_u\mid\mathcal F_n]=P_{H_n(u)}(X_n).
$$
Indeed, integrate both sides against all integer powers of $X_n$ and use the Poisson formula on the left and uniformity of $X_n$ on the right. Pick $u_1,u_2$ with $H(u_1),H(u_2)$ linearly independent over the reals by openness. For each, the conditional expectation converges almost surely, and changing $H_n(u_i)$ to $H(u_i)$ introduces a uniformly vanishing error. The Poisson kernels stay bounded away from zero. The two limiting kernel readings determine the two real scalar products of $X_n$ with the limiting poles, hence force convergence. A constant limit would destroy this argument.

## Possible geometry failures

* In the affine example $g(z)=Az+b$, $A>1$, the exceptional coordinate $-b/(A-1)$ really does give a common real coordinate for all scaled windows. The limit law is continuous. Removing this one possible limit and taking a countable interval exhaustion avoids any estimate across that line.
* In the translation case, $y_n$ may change without bound. The overlap argument compares a **fixed** finite number of steps, with endpoint monotonicity extending the comparison. A fixed lower bound on $|x_{n+1}-x_n|$ alone would be inadequate.
* An approach along an inner orbit can be tangential. We used Hardy-space approximation for the boundary identity and a distinct vertical segment for the area inequality. No angular regularity at the Denjoy–Wolff point is invoked.
* On every window the actual joint law may be strongly dependent. Equation (4) uses Tonelli for nonnegative terms and only the marginal densities. Rounding a bounded subsequence up to multiples of the period uses that $f$ is entire.

## Reproducible diagnostics

Run python3 -I -B check.py in this directory. The script compares (1) with weighted inverse branches of finite Blaschke products, including centered maps of higher local degree. It also tests the conjugation sign and both window geometries. These are numerical and elementary checks. Neither general convergence nor priority is machine certified. The review is internal.
