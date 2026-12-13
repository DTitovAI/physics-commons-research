# Moving layers and sharp information requirements for turbulent statistics

Denis Titov · Independent researcher · DTitovAI · 13 December 2026 UTC  
Proposed partial result for [Physics Commons PC-714](https://openrsi.foundation/openrsi-physics/#commons/p/PC-714). Developed with OpenAI Codex. The full argument requires mathematical review.

## Main claim

For a specified class of unforced three-dimensional incompressible Navier–Stokes flows, two budgets have different behavior at small viscosity. Large-scale energy is accessible to fixed accuracy at bounded information cost. Resolving the full spectrum, or even one particular energy transfer across the fast band, requires a growing number of spatial observations and a much higher moment degree. We give both a forecast and lower bounds against alternative choices of observations. The same information orders appear for centered Reynolds stress.

**Setting.** On the probability torus of side $2\pi$, take $\nu=\kappa/N^2$ with integer $N$ large and $1\le\kappa\le4$. In every realization the initial field is divergence-free and satisfies [the band and remainder hypotheses, including (1)](frame.md). These allow modes $h+Nne_3$ with $|h|\le N/8$, including adjacent frequencies $N,N+1$. The slow offsets have a uniform analytic bound. In the fast direction we sum the $\ell^2$ norms of dyadic frequency blocks. No uniform decay of the tail in the fast block index is required. The remaining initial field has $L^2$ norm at most $B e^{-N/8}$. The slow vertical velocity may be of order one.

**Information.** The class parameters are known. Choose $D$ real continuous linear functionals of each initial field. The available data are the exact ensemble means of all monomials of total degree at most $p$ in these readings. Thus $D$ counts spatial readings per realization and $p$ is the maximum moment order. Even a finite rule may require up to $\binom{D+p}{p}$ scalar moments, with no bound here on sampling effort, numerical conditioning or run time. The forecasts are finite polynomials and time integrations from the equations, without fitted coefficients.

**Theorem.** For each fixed $B>0$ there is a common $T(B)>0$ independent of $N,\kappa$. Take any probability law on Leray–Hopf trajectories with these initial conditions. Use expected modal energy $E_j=\mathbb E|\widehat u_j|^2/2$, nonlinear input integrated from time zero as in (25), and Reynolds stress $\mathcal R=\mathbb E[u\otimes u]-\mathbb Eu\otimes\mathbb Eu$. The following are worst-case results over the indicated laws.

* **Large scales.** With $p=O(1+\log D)$ the spectrum on $|j|\le N/16$ in sum norm, and cumulative input for all balls there, have error at most $C_B(D^{-2}+e^{-c_B N})$ uniformly on $[0,T]$. For energy of the single pair $\pm(1,1,-1)$ at each fixed $t_*>0$ in this interval, the lower bound is $c_{B,t_*}D^{-2}-C_B e^{-c_BN}$. Thus the power matches, for instance for polynomial budgets. Low Fourier coefficients of the uncentered second product satisfy the corresponding integrated bound.
* **Resolving fast scales.** Fix $0<\tau_0\le T$, a constant $A\ge1$ and any sufficiently small fixed absolute error. Uniformly for $t\in[\tau_0,T]$, the entire energy spectrum in sum norm, two-point correlations in the norms of Section 8, cumulative input across all balls of radii up to $AN$, and centered stress in spatial $L^1$ are achievable together with
$$
 D=O(\sqrt N),\qquad p=O(N).
$$
  For each of the full spectrum, cumulative input, and centered stress these orders are necessary separately. Already the scalar ball energy or input at radius $N$ at one fixed positive time needs both orders. For stress the lower bounds also hold for the spatial average of one diagonal component integrated over the second half of the interval. The full stress admits the same upper orders in space-time $L^1$ starting at zero. At fixed $\kappa$ the two budgets scale as $\nu^{-1/4}$ and $\nu^{-1/2}$ respectively.
* **Strength of the lower bounds.** The spatial obstructions allow the observer to know the initial mean and two-point covariance for free and receive the full joint law of the chosen readings. Each new functional may be chosen deterministically from these data and the joint law of the earlier readings. This does not cover choices depending on a particular sample. The degree obstruction allows all initial spatial moments up to the prescribed order. The two resources are tested in separate experiments. For spectral energy and transfer the degree obstruction also holds after random translation to statistical homogeneity.

The upper bounds hold for every such trajectory law, with no selection hypothesis. The constants in the second item may depend on $B,T,\tau_0,A$ and the tolerance. The guaranteed time can be very short. We give no universal coefficient relating a practical measurement budget to a percentage accuracy.

## Proof map

1. [The obstruction and change of variables](frame.md) · [Short-time diagnostic](beat.md). A vertical offset of one creates a slow vertical wave absent in the exactly repeated example. The fast angle follows the slow velocity.
2. [Pressure and uniform solvability](bounds.md). Heat smoothing offsets a derivative in the angle. The moving projection preserves the correct divergence constraint.
3. [Physical reconstruction](physical.md). A curl corrects the cut-induced defect. Analytic tails pay for physical growth of order exponential in $N$ on a short interval.
4. [Finite observations](observation.md). Integrated heat decay gives two powers of the omitted fast index. Analytic dependence yields a finite moment forecast.
5. [A fixed-time beat and sharp large-scale lower bound](sharp.md). A kernel of the observations hides the sign of a cubic contribution.
6. [Stress and moment degree](centering.md). An explicit shear distinguishes two positive laws whose low-degree moments match.
7. [Spatial necessity](hidden.md). A hidden velocity of order $1/N$ changes the phase of a carrier by a finite amount.
8. [Full spectrum and energy transfer](spectrum.md). The two side frequencies fall on different sides of a single cutoff. The resulting gap survives the viscosity term in the transfer balance.
9. [An explicit precision obstruction](precision.md). Two finitely supported shear laws have identical initial velocity tensors through order three. All higher raw moments of unit linear readings differ by at most $O(N^{-4})$, yet a single ball input and a stress component differ by fixed amounts.

## Scope relative to earlier work

[Issue 673](https://github.com/OpenRSI-Foundation/physics-commons/issues/673) used an exact vertical repetition and a bound on the vertical velocity multiplied by $N$. It obtained $D^{-2}$ spectral and $D^{-1}$ cumulative-input errors for that class, including all radii. Here exact repetition and the vertical rescaling assumption are dropped. We pay with a stronger dyadic summability condition, analytic control of three slow variables, and restrictions on the transfer radii. The classes are not nested. The two results do not conflict. A dynamically evolving fast phase has earlier precedents in multiscale analysis, as detailed in [the source notes](sources.md).

These data can have high Reynolds number, but they impose a preferred direction and widely separated bands. No theorem for generic developed turbulence, statistically isotropic ensembles across a continuous range of scales, noisy moments, long times, or instantaneous transfer at every frequency is asserted. In particular, a counterexample to an estimate for one choice of coordinates would not disprove the earlier theorem in its own domain.

[Reproduction instructions and limitations](log.md) · [Selected technical development record](trace/trajectory.jsonl) · [Exact arithmetic results](checks.txt) · [Lean results](lean-check.json)

