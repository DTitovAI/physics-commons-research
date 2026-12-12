# Predicting two-way transfer with rapidly layered three-dimensional data

Denis Titov · Independent researcher · DTitovAI · 13 December 2026  
Interactive work with OpenAI Codex. Proposed partial result for [Physics Commons PC-714](https://openrsi.foundation/openrsi-physics/#commons/p/PC-714).

## Question and answer

Can one forecast correlations and energy exchange from finitely many initial observations on a time interval that stays positive at small viscosity, even if the data can hide order-one energy in unobserved modes and those modes can feed the large scales?

For a class of the **unforced three-dimensional incompressible Navier–Stokes equations**, yes. Work on the fixed physical torus at viscosity $\nu=\kappa/N^2$, with $N$ a positive integer and $1\le\kappa\le4$. The physical velocity has horizontal components $U(x,Nz)$ and vertical component $W(x,Nz)/N$. The input law satisfies [bound (1)](dynamics.md) samplewise. This requires horizontal analyticity, vertical periodic repetition and control of the rescaled vertical mean. The vertical profile needs no uniform high-frequency decay. All three velocity components evolve. There is no prescribed background, external forcing, fitted parameter, special parity or assumed future regularity.

**Theorem.** Fix $B>0$ in (1), $0<T\le\min(1,(65536B)^{-2})$ and $0<t_*\le T$. Take worst cases over these initial laws. The parameters of the class including $N$ are known. Error constants may depend on $B,T,t_*$, uniformly in $N,\kappa$. For $D$ real scalar linear measurements of each initial velocity, assume their exact joint moments through a sufficiently large multiple of $1+\log D$ are available. The following worst-case orders are achievable and cannot be improved, even by giving a fixed design the full joint law of its measurements and the full initial covariance.

| Prediction target | Error order |
|---|---|
| Expected energy of one fixed large-scale Fourier pair at $t_*$, specifically $\pm(2,1,0)$ | $D^{-2}$ |
| Entire expected energy spectrum in sum norm at $t_*$ | $D^{-2}$ |
| Two-point second moment in spatial $L^1$, uniformly in separation, at $t_*$ | $D^{-2}$ |
| Expected net nonlinear input integrated from zero through $t_*$ into every Fourier ball, worst error over radii | $D^{-1}$ |

The bounds also control Reynolds stresses and the instantaneous transfer vector at positive times. The loss of one power for net transfer comes from the initial layer and a cutoff that can move to high frequency. The large-scale energy lower bound holds even for sequential deterministic measurements selected using the previous joint observation laws and the entire initial covariance. Joint moment counts and observation noise are not included in $D$.

**Physical resolution.** If observations instead cover a Fourier ball of radius $K_{\rm obs}$ at time zero, the corresponding errors for the fixed energy pair and the transfer curve have orders $(1+K_{\rm obs}/N)^{-2}$ and $(1+K_{\rm obs}/N)^{-1}$. Vanishing worst-case error along $\nu\to0$ requires and, with sufficiently many moment orders, follows from $\nu K_{\rm obs}^2\to\infty$. Here the same lower bounds hold for homogeneous ensembles.

## Why it works and what remains

The forecast controls the time integral of the omitted disturbance and its instantaneous size multiplied by elapsed time. We use the mean equation to avoid amplifying the vertical pressure by $N$. A weighted comparison then propagates the disturbance through all subsequent interactions. A second step allocates fewer vertical measurements at large horizontal wave numbers. Random signs hide a three-wave correlation even from observers who know the complete initial covariance.

The approximation uses richer initial statistics as accuracy increases. No exact autonomous closure at order two is asserted. The time estimate is conservative. For instance $B=1$ gives only $T\le 2^{-32}$ in these units. Its significant feature is independence of viscosity. The vertically repeated, horizontally analytic class does not represent arbitrary broadband developed turbulence. The general question in PC-714 remains open.

## Reading and verification

1. [Dynamics, stability and uniqueness](dynamics.md). The central step is (6), especially the early/late split leading to (7).
2. [Forecast and error bounds](forecast.md). Formula (12) uses the incompressibility cancellation with a bounded Fourier multiplier testing the modal errors.
3. [Matching examples and the physical cutoff](sharpness.md). Formula (16) retains coupled feedback. Formula (19) only needs a transverse shear.
4. [Choosing the measurements and limits of sequential information](design.md). Section 5 matches the full prior covariance as well as the adaptive observation history.
5. [Sources and scope](sources.md) and [work log](log.md).

Run `python3 -I -B fourier.py` and `python3 -I -B probes.py` with Python 3 and assertions enabled. Both use the standard library. [Expected output](check.txt), [direct Fourier test](fourier.py), [measurement test](probes.py). The scripts check finite examples in exact arithmetic. With the Lean and Mathlib versions in the [local report](lean-check.json), run `lake env lean Resolution.lean` in a Mathlib project. [Ten supporting lemmas](Resolution.lean) cover scalar inequalities and projector identities. The analytical estimates require mathematical review. The [verification extract](trace.jsonl) records selected redacted tool operations and outputs.
