# Correlation closure, long-time bias and observability in a Vlasov–Poisson wave

[PC-5925](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5925) · Written result for an invariant kinetic class. Independent review requested.

* [Closure and rates](closure.md). With a specified lift, two-time correlations give a causal mean and flux law for **any** sampling interval. The self-consistent field is nonzero. For nonstationary data the two density norms relax as $t^{-1/2}$ and $t^{-3/2}$ with exact positive leading constants. Averaging after each step changes the equilibrium prediction. We derive its distinct diffusive time scale and a gap. Spatial filtering alone gives a weak expansion for effective density-level volumes.
* [How much history suffices?](history.md). Without the lift, finitely many full mean distributions can agree while stationary means differ. In contrast, an exact interval determines the full initial density in the occupied bands. The proof uses a local finite-jet construction and isolation of resonant orbit endpoints. A separate noise estimate forecasts low velocity frequencies, with a weak resolution bound. There is no uniform long-horizon guarantee under an amplitude bound alone.

**Restriction.** The spatial mean is velocity-resolved in three dimensions. The active perturbations redistribute transverse tags on a fixed longitudinal wave. Integrating over the tags removes the entire perturbation. The paper does not provide a closure for generic self-generated turbulent fields, nor a universal effective collision rate.

## Tests and reproduction

From this folder run

~~~sh
python3 -IB check.py
python3 -IB windows.py
python3 -IB replay.py
~~~

The first program uses NumPy (tested with 2.3.5). The others use the Python standard library. See [numerical output](checks.txt), [finite jet and interpolation tests](windows.txt), [work log](log.md) and [technical actions](actions.jsonl). Replay reconstructs files from the selected edit records without executing recorded command strings. Floating-point results can vary slightly.

For $a=u^p(2s-1)$, $p=1,2$, the program uses the smooth bump $\exp(1-1/(1-x^2))$ at normalized coordinate $x$ from center to edge of each energy interval. On each orbit take the normalized discrete Fourier transform of $u^p$ on a uniform time grid over one period. Equation (3) requires $\sum_{n\ne0}|A_n|^2/|n|$, including both signs of the harmonic index. The squared bump multiplies this sum. The unweighted variance is retained only as a diagnostic. The speed-to-energy Jacobian is $1/|u|$, the two speed signs contribute equally, and the squared tag integrates to $1/3$. The weighted targets agree to relative error below $10^{-9}$ on increasing the number of energy and angle nodes from $(512,128)$ to $(1024,256)$.

For the squared-velocity test the trapped signal repeats after half a period. The program checks that odd modes vanish numerically and that modes 2 and 4 are present. Omitting the weight increases the two target constants by 13.82% and 22.19% in this test.

The separate time evolution uses the Jacobi addition formulas. On the trapped branch write $\mu=(1+e)/2$, $\sin(z/2)=\sqrt{\mu}\,\mathrm{sn}(q|\mu)$, $u=2\sqrt{\mu}\,\mathrm{cn}(q|\mu)$ with $\dot q=1$. On the positive passing branch use $\sin(z/2)=\mathrm{sn}(q|1/\mu)$ and $u=2\sqrt{\mu}\,\mathrm{dn}(q|1/\mu)$ with $\dot q=\sqrt{\mu}$. Form the even and odd parts of the backward velocity in $z$ before quadrature. Independent Runge–Kutta tests include both signs of $u$. At $t=1024$ the two scaled squared errors agree with the weighted predictions to within 0.48% for $p=1$ and 1.94% for $p=2$. The final pair of grids uses 2048 and 3072 nodes per coordinate for $p=1$, and 4096 and 5120 for $p=2$. The tolerances are 2.5% for the asymptotic comparison and 0.3% for refinement. The early flux is far outside its asymptotic range. The discrete correlation recursion is checked separately on six angular rings. The jet tests use polynomial maps and the interpolation test uses a bounded rational signal. These diagnostics do not certify the continuous proofs.

In a Lean project with Mathlib run `lake env lean Projection.lean`. [Lean source](Projection.lean) and [environment and report](lean-report.json) cover eight auxiliary statements, including unrolling the projected state for an arbitrary number of steps. Neither the spectral inversion nor the kinetic theorems have been formalized.

## Sources and distinctions

* [Schekochihin](https://arxiv.org/abs/2010.00699), [Ewart, Brown, Adkins and Schekochihin](https://arxiv.org/abs/2201.03376), [Ewart et al.](https://arxiv.org/abs/2409.01742), [Nastac et al.](https://arxiv.org/abs/2503.17278) give the plasma context, including microgranulation, effective phase volumes and the fluctuation spectrum. The fixed filter here does not model the collisional cutoff.
* [Jacob Damböck, #382](https://github.com/OpenRSI-Foundation/physics-commons/issues/382) studied bin-resolved memory for a magnetized slab. [My earlier #953](https://github.com/OpenRSI-Foundation/physics-commons/issues/953) used a mobile tagged population, matched initial readings and moments, and orbit inversion in a magnetized wave. The present paper reuses the tag and orbit ideas. It adds the exact correlation law, the reset comparison, strong asymptotic constants, arbitrary finite-time matching and continuous-history inversion.
* [Lin et al.](https://arxiv.org/abs/2101.05873) and [Tian et al.](https://arxiv.org/abs/2108.13288) discuss correlation-based Mori–Zwanzig recursions. The projection identity is standard. [Hadžić et al., Theorem 1.3](https://arxiv.org/abs/2405.17153) give related half- and three-halves-power estimates for spatial density and gravitational force. Here the observables are different and the squared-norm asymptotics include both signs of passing particles and trapped particles.
* [Hénaut](https://annals.math.princeton.edu/wp-content/uploads/annals-v159-n1-p10.pdf) provides background on planar webs. The local jet lemma is proved directly. [Ransford](https://arxiv.org/abs/2011.05420) gives the convolution support result. For related analytic extrapolation see [Demanet and Townsend](https://math.mit.edu/sites/icg-old/papers/stable-extrapolation.pdf).
