# How much initial information predicts the flux of a rough three-dimensional flow?

Denis Titov (DTitovAI), Independent researcher · 12 December 2026 · Developed with OpenAI Codex

Local working paper for [PC‑714](https://openrsi.foundation/openrsi-physics/#commons/p/PC-714). Proposed partial results for mathematical review. No general closure or independent verification claimed.

### Main result to check first

For each prescribed finite order of initial velocity moments, [the fixed-pair construction](fixed-pair.md) gives two **fixed** homogeneous, isotropic initial laws in three dimensions with bounded speeds, one-third Hölder increments, common second-order structure functions comparable to distance to the power $2/3$, and finite initial dependence range. They agree on all initial spatial moment functions through the prescribed order.

Let the wave-number cutoffs $q_j$ be a sufficiently separated geometric sequence. At viscosities $q_j^{-4/3}$ and observation times $\tau_0 q_j^{-2/3}$ the two expected instantaneous nonlinear fluxes through a smooth cutoff at $q_j$ are separated by a strictly positive constant independent of $j$. The means are calculated at positive viscosity with unique bounded mild solutions through these times. The dependence range stays fixed. The observation time **decreases** as the Reynolds number increases. The proof gives no practical lower estimate for the gap in the random ensemble. It uses specially arranged fields, and the chosen laws can depend on the moment budget.

The argument first checks a finite cell's coefficient. Separately marked cells are inserted on infinitely many scales with a common random geometry. A weak background at every dyadic scale provides the lower bound on the structure function. A location-dependent, scale-dependent change of frame removes large translations without conditioning on the current mark. [The viscous window and local comparison](zoom.md) justify passing to that cell at shrinking physical times. The limit in the proof chooses the fixed scale ratio and background amplitude before the sequence of observations.

### A complementary prediction result

On a fixed $2\pi$ periodic cube take arbitrary unforced incompressible Leray–Hopf paths with initial supremum norm plus initial spatial $C^h$ seminorm bounded by one, $0<h<1/2$. Only the **initial** increments are assumed bounded in this way. For small dimensionless $t$ with $0<\nu\le t^{(1+h)/(1-h)}$, we bound the best possible worst-case error over such laws. The initial data are complete spatial moment tensors at every configuration, not a finite sample of sensors.

For $h=1/3$, up to class-dependent constants, the minimax absolute errors at the fixed first Fourier shell are

| Initial data | Instantaneous nonlinear input | Accumulated input or final energy |
|---|---|---|
| Through order two | $1$ | $t$ |
| Through order three | $t(1+\log(1/t))$ | $t^2(1+\log(1/t))$ |
| Through any fixed order at least four | $t$ | $t^2$ |

These are error rates, not the exact optimal constants. For example, having orders through six rather than four can still improve constants or individual predictions. For fourth-order data at uniform error $\epsilon$ with lower moments exact, the instantaneous risk scales as $t[1+\log_+(\epsilon t^{-3/2})]$. The proof gives a scale cutoff for the measurement-dependent term. These conclusions do not put a bound on the number of experimental samples required.

### Order of reading

1. [Comparison and upper bounds](upper.md) prove the short-time rule by solving a smoothed Euler problem for comparison only. Evaluation of the rule uses a filtered quartic polynomial of the initial field. The crucial estimate is the smaller weak error for quadratic quantities relative to the velocity error.
2. [Matching examples](lower.md) give the phase transition at $h=1/3$, the logarithm at third order, and the obstruction for any fixed higher order. These examples alone may vary with prediction time.
3. [Precision and measurement noise](noise.md) give matching bounds under worst-case errors in the observed statistics.
4. [A moving cutoff](moving-cut.md) treats energy passing between scales as the cutoff increases. [The viscous comparison](zoom.md) reaches small fixed multiples of $\nu^{-3/4}$ at time $\lambda\sqrt{\nu}$ for sufficiently small $\lambda$ at the critical exponent. This is a different joint regime from the first table.
5. [The fixed pair](fixed-pair.md) gives the separate whole-space obstruction, with the same two initial distributions across all tested scales.

The preceding [issue 646](https://github.com/OpenRSI-Foundation/physics-commons/issues/646) used a bounded initial gradient and a half-Hölder bound on that gradient in the broad short-time result. Its long-time statement used a special angular family and regions growing with the prescribed horizon and tolerance. The present study allows arbitrarily rough gradients at the start under an increment constraint. It neither extends the old $1/8$ horizon to this larger class nor settles fixed-time flux prediction for general developed turbulence.

### Local checks

Run the following commands from the paper directory with assertions enabled. The first uses only the Python standard library. The second uses NumPy 2.3.5. For the third use the Lean 4.35.0 and Mathlib revision in the report, giving the absolute path of the source to the local Mathlib environment.

```text
python3 -I -B check_exact.py
python3 -I -B numerical.py
lake env lean Scale.lean
```

[Exact checks](check_exact.py) and [output](exact.txt) cover the three-sign laws, the pressure projection in the lacunary construction, and cell coefficients through order 14. [Numerical checks](numerical.py) and [output](numerical.txt) compare the finite viscous cell on two resolutions and test flux and its derivative on a 3D trigonometric field. [Lean source](Scale.lean) and [compiler report](lean-check.json) cover eleven auxiliary statements, including the coefficient at observation order four. Neither the local-limit argument nor the minimax theorems have been formalized. See the [work log](log.md) and [source notes](sources.md).

