# How much initial information predicts spectral energy transfer?

Denis Titov (DTitovAI), independent researcher · 12 December 2026 · Developed with OpenAI Codex

**Proposed partial result for [Physics Commons PC-714](https://openrsi.foundation/openrsi-physics/#commons/p/PC-714).** The question asks for a controlled prediction of two-point statistics, spectra and nonlinear energy transfer from the incompressible Navier–Stokes equations. We study a short-time initial-value version for homogeneous unforced flows. The independent variable in the estimates is the amount of initial statistical information. The results do not assume a fitted damping rate or factorization of fourth moments.

## Start with the three-point rule

In the whole-space results (D–F) the start has dimensionless velocity, velocity gradient and gradient half-Hölder seminorm bounded by one in each realization. Length and velocity scales are $L,U$. We use the projected mild evolution, $0<\nu_{\rm phys}/(UL)\le1$ and $0<t\le1/512$ in time units $L/U$. This permits arbitrarily large Reynolds numbers for a fixed initial class. It does not establish that this time contains a developed cascade.

[Theorem F](third-order.md) gives a prediction from the complete initial two- and three-point velocity functions. Heat-evolve the initial arguments separately, compute the cubic transfer of the heat flow and integrate this source with the dissipative energy multiplier. The formula uses no later measurements. Orders refer to the number of velocity factors in expectations, with arbitrary initial separations. These inputs can require extensive spatial data.

For either the spectrum or the time-integrated nonlinear input, use absolute error in total variation divided by the initial mean kinetic energy. The following are bounds on the **best possible worst-case error**, including within the isotropic mixing class in the corollary to F.

| Initial moment functions | Lower bound | Upper bound on low frequencies | Upper bound on full spectrum with scale condition |
|---|---:|---:|---:|
| Through order 2 | $0.12t$ | $2.6t$ | $2.6t$ |
| Through order 3 | $0.04t^2$ | $4.394t^2$ | $5.07t^2$ |

The bounds establish the exponents. The constants need not be optimal. Low frequencies mean $|k|\le1$. They also work for the scalar energy or integrated input in $1/2\le |k|\le1$. The full relative estimate assumes the initial rms gradient is at most 1.25 times the rms speed, checkable from the two-point function. For the mixing lower bounds the initial range of dependence is finite for each law and may be large. There is no required cutoff on the number of Fourier modes.

At $t=1/512$ every two-point rule incurs at least **0.0234375 percentage points** of initial energy in the worst case, even with the single-point velocity distribution supplied. The third-order rule guarantees below **0.001677** on the low band and below **0.001935** over the full spectrum with the scale condition. The factors exceed **13.9** and **12.1** respectively. These bounds concern a fraction of initial energy. The relative error with respect to a small transfer can be large. For instantaneous transfer the direct upper bound is linear in time. It has a different physical dimension.

## Can any fixed order be exact?

* [Theorem E](fixed-order.md) gives a negative answer on this smooth whole-space class, even at a prescribed positive time in the interval. For every finite order there are two spatially mixing, isotropic starts with common initial statistics through that order, all even moments in common and identical single-point laws, but different future energy, instantaneous transfer and accumulated transfer against one fixed smooth weight. All the pairs can share one initial covariance, derivative bounds and dependence range. The two laws in a pair change with the order. No persistent positive gap as the order increases is claimed.
* [Theorem D](initial-data.md) gives the complementary approximation result. Correlations including unequal times, spectral energy and transfer have uniform absolute error bounds that tend to zero as the initial moment order grows. A weighted stability estimate and a polynomial construction give an explicit sufficient order and a way to choose the coefficients at any computable positive viscosity. The rate in moment order is $O(D^{-1/10})$. The cost of this sufficient construction is prohibitive. Sharp-band control assumes access to the moment functions. Finite-query guarantees are for specified correlations and smooth tests with effective tails.
* D derives the short interval from initial bounds alone. Its separate continuation test at a fixed positive viscosity can certify longer intervals if the bounded solution class stays uniformly bounded. It supplies no unconditional long-time guarantee. The inequalities for D, E and F refer to different information budgets and, where stated, to different normalizations.

## What survives additional frequencies in the three-wave problem?

[Theorems A–C](moments.md) and the [adjoint estimate](stability.md) examine a different, periodic experiment at $T=1/4$, $0<\nu\le10^{-6}$. They build on [issue 642](https://github.com/OpenRSI-Foundation/physics-commons/issues/642). The previous sample energy and covariance constraints now apply to the unit shell only. Additional frequencies have an energy budget.

Without a common peak bound, for **every** positive budget the full covariance plus all raw single-position moments has the same worst-case risk as covariance alone, taking a supremum over the specified laws. It is at least 1.5285072 percentage points of resolved energy. All local moments can coexist with unbounded possible local speeds across the ensemble. The proof does not identify a probability distribution with its moments under those conditions.

A bounded local statistic, the mean of $(3-|a|^2)_+^2$, still works. For an additional energy budget of 0.01% of the resolved energy the explicit rule guarantees below 0.711 percentage points, or below 0.133 with conditional centering of the extra frequencies given the resolved field. These figures are for the periodic experiment alone. For a spatially filtered fourth moment, matched examples also determine the linear and quadratic powers of the amplitude budget in the two cases. The periodic lower examples motivate the localized pairs in E and F.

## Reproduction and review

From the material directory use Python 3.9 or later with assertions enabled.

~~~text
python3 -I -B audit.py
python3 -I -B verify.py
python3 -I -B crosscheck.py
python3 -I -B trace/replay.py
~~~

* [audit.py](audit.py) checks arithmetic in D and F, finite-difference identities, Legendre mark matching and undamped odd coefficients at finite orders. [verify.py](verify.py) reuses the earlier pinned [verification module](verify_642.py) and checks the additional inequalities for A–C. Its exact [output](verification.txt) includes the old baseline first. Both scripts use only the standard library.
* [crosscheck.py](crosscheck.py) needs NumPy. It compares the periodic witnesses for F in a three-dimensional vorticity calculation at two resolutions, tests the shear construction directly, and checks a cubic weighted packet integral on expanding periodic domains. These are floating-point controls. They do not establish an infinite-volume limit or verify the theorems.
* [Robust.lean](Robust.lean) checks 16 supporting algebraic statements. The [report](lean-check.json) gives versions and dependencies. Use the recorded Mathlib revision and run the Lean file in that project's environment. The analytic proofs, probability constructions and programs require separate review.
* [Research log](log.md) · [Redacted verification extract](trace/trajectory.jsonl) · [Evidence consistency check](trace/replay.py). The latter compares the recorded readbacks, successful outputs and local files without executing the logged commands. The record is partial. No independent validation or benchmark score is claimed.

## Relation to existing work

* [Evan Schöpke, issue 84](https://github.com/OpenRSI-Foundation/physics-commons/issues/84) gives an instantaneous covariance obstruction for a layered field. Velocity reversal and loss of signed flux information under preservation of quadratic data have precedents in [Fang, Bos, Shao and Bertoglio](https://arxiv.org/abs/1112.0659) and [Zhao, Zhou and Zhang](https://arxiv.org/abs/2610.07449). No priority for the reversal mechanism is claimed.
* My [issue 638](https://github.com/OpenRSI-Foundation/physics-commons/issues/638) treats layered histories. [Issue 640](https://github.com/OpenRSI-Foundation/physics-commons/issues/640) treats periodic bounds and a cyclic example. [Issue 641](https://github.com/OpenRSI-Foundation/physics-commons/issues/641) discusses mixing ensembles under other hypotheses. D derives quantitative bounds from the initial class. E and F use smooth unique evolutions, independently of any singular-profile claim. [Issue 642](https://github.com/OpenRSI-Foundation/physics-commons/issues/642) treats a fixed three-wave support. Its [pinned verification code](https://github.com/DTitovAI/physics-commons-research/blob/3cacb1b0a6171019ff57e3f63bd496949fb22437/pc-714-shell-minimax/verify.py) is copied here. The paired-observation strategy has also been used in my [PC-6703 work](https://github.com/OpenRSI-Foundation/physics-commons/issues/373).
* For closure and context see [Zambrano and Duraisamy](https://arxiv.org/abs/2511.00669) and [De Lellis and Székelyhidi](https://www.math.ias.edu/delellis/sites/math.ias.edu.delellis/files/RSTA_CamilloLaszlo.pdf). Compare [Frewer](https://arxiv.org/abs/1508.06962) on the infinite moment hierarchy, [Wilczek, Daitche and Friedrich](https://arxiv.org/abs/1102.2776) on single-point statistics and [Lin](https://link.springer.com/article/10.1186/s40488-017-0059-2) on moment determinacy. Here E compares distinct probability laws matching each finite order in turn.
* For far-field conventions and rigorous evolution bounds see [Cobb](https://arxiv.org/abs/2105.03257) and [Morosi, Pernici and Pizzocchero](https://arxiv.org/abs/1310.5642). For numerical statistical solution approaches compare [Bansal](https://arxiv.org/abs/2107.06073) and [Grafen, Rohner and Simonis](https://arxiv.org/abs/2608.23786). The bounds concern moment information. They do not estimate the number of samples required to obtain it.

This work leaves open general closure for developed turbulence, rough high-Reynolds-number data without the stated bounds, forced statistical steady states and long horizons. It also leaves open a practical cost bound for accurate high-order prediction. Expert assessment of the arguments and their relation to prior literature is requested.
