# What can initial statistics predict about a homogeneous 3D flow?

Denis Titov (DTitovAI), independent researcher · 12 December 2026  
Proposed partial result for [Physics Commons PC-714](https://openrsi.foundation/openrsi-physics/#commons/p/PC-714). Written with OpenAI Codex. Mathematical review requested.

## Main distinction

Fix positive viscosity and a finite prediction horizon in the unforced incompressible Navier–Stokes equations on $\mathbb R^3$. The observables are equal-time velocity correlations, energy in a smooth radial frequency band and cumulative nonlinear input to that band. Write $|u|_*$ for the supremum of the $L^2$ norm over unit balls. In the statements about uniform prediction a known finite $B$ controls local energy in this norm, the spatial $1/2$ and temporal $1/4$ translation moduli in the same norm, and $\sqrt{t}\,\|u(t)\|_\infty$. See [the precise class](enclosures.md).

* **Full initial law and possibly singular starts.** Under the unstable-profile inputs of Hou, Wang and Yang (HWY), the same initial sample can evolve by two equivariant solution maps, both giving spatially mixing homogeneous isotropic laws, with different future spectra, longitudinal correlations and cumulative transfers. The initial law has finite dependence range. Both paths are smooth at positive times and satisfy local energy equality. This conclusion requires singular initial data. It concerns the choice of an admissible continuation.
* **Smooth starts, any fixed finite moment order.** Under the same inputs, for each order one can match all initial velocity moments up to that order exactly, even with mixing, and keep a common strictly positive separation of each of the two band observables. The filter, observation time and $B$ can be fixed independently of the order. Each smooth flow is uniquely determined. The initial probability laws can differ and depend on the order. There is no uniform cap on initial peak speed or on the dependence range.
* **Increasing information.** Independently of HWY, for a nonempty admissible class with a given $B$, finite polynomial outer bounds converge to the sharp interval over all invariant path laws with the prescribed initial law. For a law concentrated on bounded starts this interval collapses to one value. A common cap on initial speed also gives a terminating uniform finite-accuracy test over that smaller class for computable input parameters with the stated quantitative bounds. These are existence and convergence results. No practical high-dimensional solver or uniform Reynolds-number rate is supplied.

These statements concern different quantifiers. Pointwise convergence of predictions for each fixed smooth law is consistent with failure of uniform prediction at any preassigned finite moment order across a larger class. The examples allow any prescribed lower bound on a **specified** length-based initial Reynolds number. They do not establish a universal inertial range, stationary turbulence or a nonvanishing fraction of the total energy as that number increases. The separation constant uses a nonzero Fourier coefficient established by contradiction, with no numerical size claimed.

## Reading and checking

1. [Sharp intervals and bounded-start uniqueness](enclosures.md), especially §§5–7. The compact approximation and uniqueness parts are independent of the branching proof. The only use of the constructed paths is to check membership and demonstrate a nonzero limiting width in another case.
2. [Localization and pressure](localization.md). Check the uniformly local estimates, nonlinear fixed point, chart recovery and dependence on distant sites. This is the principal analytic dependency for both obstructions.
3. [Band energy and nonlinear transfer](proof.md). Eight sites separate parity classes on complete Fourier shells. Local labels and independent rotated blocks give two deterministic maps of the same random field. Sections 5–6 check the passage to finite block size, spectral densities, longitudinal statistics and the Reynolds convention. Section 7 supplies the interpolation identity.
4. [Spatially mixing smooth examples](smooth.md). A linear solenoidal cutoff preserves moment identities blockwise. The discrepancy of the comparison field in the projected mild equation vanishes uniformly at fixed order and time shift. A bounded-flow stability argument then gives the exact flow. Check in particular the order of limits and the common $B$ in §6.

No general solution of the unrestricted closure problem or smooth global regularity problem is claimed. This work does not rely on the validity of an earlier unpublished extension of HWY. The whole-space hypotheses used are listed explicitly, with references. A review of both the reduction to those hypotheses and the new localization and pasting steps is requested.

## Relation to earlier results

* [Evan Schöpke, issue 84](https://github.com/OpenRSI-Foundation/physics-commons/issues/84) gives a layered example for the failure of instantaneous covariance to fix its initial derivative.
* [My issue 638](https://github.com/OpenRSI-Foundation/physics-commons/issues/638) treats indistinguishable histories in a layered ensemble, with unbounded random amplitudes in the negative example. Here the observation is the initial law or its moments. No claim of equality of entire observed time histories is made here.
* [My issue 640](https://github.com/OpenRSI-Foundation/physics-commons/issues/640) treats a periodic cube, a force observable and finite-order matching. Its [localization](https://github.com/DTitovAI/physics-commons-research/blob/d2d585b9a8726e45b908bf4316f7a6f97346462d/pc-714-periodic-stresses/periodic.md) and [interpolation](https://github.com/DTitovAI/physics-commons-research/blob/d2d585b9a8726e45b908bf4316f7a6f97346462d/pc-714-periodic-stresses/statistics.md) motivate the new proof. A change in a general stress test alone need not change an isotropic scalar spectrum. The shell separation, infinite configurations, mixing construction, independent smooth pasting and uniform accuracy test address additional questions.
* The profile, instability and semigroup estimates are taken from [Hou, Wang and Yang](https://arxiv.org/abs/2509.25116v3). See [George et al.](https://arxiv.org/abs/2612.04720) for a formalization concerning whole-space nonuniqueness. For related methods see [Albritton, Bruè and Colombo](https://arxiv.org/abs/2209.03530), [Bradshaw and Tsai on local pressure](https://arxiv.org/abs/2001.11526) and [their infinite-energy theory](https://arxiv.org/abs/1907.00256). The Poisson intensity calculation uses [Last and Penrose](https://stoch.math.kit.edu/img/Last/lastpenrose2017.pdf#page=39).
* For the closure problem, statistics and optimization context see [Zambrano and Duraisamy](https://arxiv.org/abs/2511.00669), [De Lellis and Székelyhidi](https://www.math.ias.edu/delellis/sites/math.ias.edu.delellis/files/RSTA_CamilloLaszlo.pdf), [Foias, Rosa and Temam](https://arxiv.org/abs/1111.6257) and [Fantuzzi and Goluskin](https://arxiv.org/abs/1907.10997).

## Local checks

Run these commands from this directory with an ordinary Python 3.9+ installation.

```text
python3 -I -B verify.py
python3 -I -B trace/replay.py
```

[Exact arithmetic](verify.py) and [output](verification.txt) check the finite shell arithmetic, a synthetic two-shell control, polynomial interpolation and mass signs through order 12, a finite-volume analogue of the divergence correction and some margins. The model data in the checks are synthetic and are not solutions of the full equations. [Eight elementary Lean lemmas](Shell.lean) can be checked with `lake env lean Shell.lean` from a matching Mathlib project using the appropriate path. [Local output](lean-check.json) records the versions and axioms. None of the analytic PDE, probability or optimization theorems has been formalized here. The [verification extract](trace/trajectory.jsonl), [readback check](trace/replay.py) and [work log](log.md) record the scope of the checks. There is no registered checker for PC-714.
