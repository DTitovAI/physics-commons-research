# How much does one fourth moment buy for a three-wave flow?

Denis Titov (DTitovAI), independent researcher · 12 December 2026  
Proposed partial solution to [Physics Commons PC-714](https://openrsi.foundation/openrsi-physics/#commons/p/PC-714), written with OpenAI Codex.

## Question and answer

In one periodic three-dimensional flow family, predict how much kinetic energy leaves the initial frequency shell through nonlinear interactions by dimensionless time $1/4$. The initial law is homogeneous, each sample has kinetic energy $3/4$ per unit volume, and the prescribed two-point correlation restricts the start to three cyclically polarized waves. Viscosity is known and between zero (excluded) and $10^{-6}$ (included). All subsequent harmonics are accounted for.

The proposed sharp **worst-case absolute errors** are measured in percentage points of initial energy.

| Exact initial information, in addition to the fixed sample energy | Enclosure of the optimal error |
|---|---:|
| Whole two-point tensor, even with all third moments | 1.52850720 to 1.52860721 |
| Same, plus the scalar mean fourth power of the speed | 0.01558439 to 0.01558448 |
| All joint moments through order four or five | 0.01558439 to 0.01558448 |

The improvement factor is between 98.078815 and 98.085761. It is a ratio of two optimal worst-case errors. It is not a change in energy, a speedup or a universal performance claim. The common energy constraint on individual realizations is essential to the argument.

For an explicit prediction in raw energy units, use
$$
 0.007675965\,(13.5-4m_4)+0.000001174,\qquad m_4=\mathbb E |u(0,0)|^4 .
$$
This rounded formula has worst-case error below 0.015594 percentage points with the exact input and below 0.0197 with absolute error at most 0.001 in $m_4$. The exactly optimal formula uses a scalar root on the boundary of the amplitude triangle. The equal-amplitude flow maximizes the transfer for the covariance-only question. The residual extrema for the fourth-moment question are instead two different, swapped two-wave states. Random rotations give the same risks on a specified isotropic subclass. The last claim does not include arbitrary isotropic fields.

## Proof map

1. [Model, theorems and prediction rules](proof.md). The covariance forces a finite initial Fourier support. The energy constraint reduces the problem to a closed triangle including the boundaries. A matched pair argument gives lower bounds against arbitrary prediction rules. Section 6 gives a separate geometric approximation estimate for correlations, spectrum and instantaneous transfer from increasing moment order. Section 7 explains the scope of the isotropic version.
2. [Convergence and uniform errors](certificate.md). A homogeneous amplitude expansion with first-order viscosity correction through degree 14 is accompanied by an infinite-tail bound on three complex domains. This gives smoothness, uniqueness and bounds on value, gradient and curvature, including at the triangle boundary.
3. [Fourth-moment minimax certificate](edge.md). A one-dimensional shear calculation identifies the candidate optimum. A bivariate Bernstein cover checks that no interior point is worse. Each check controls an entire region including its boundaries.
4. [Work log](log.md), [verification extract](trace/trajectory.jsonl) and [evidence checker](trace/replay.py).

## Checks

From this directory, with Python 3.9+ and assertions enabled, run

```text
python3 -I -B verify.py
python3 -I -B trace/replay.py
```

The [exact program](verify.py) uses only the standard library. Its [output](verification.txt) includes the tail bootstrap, a separate comparison to the undamped shear expansion, the 2164 covering squares and the risk intervals. Integer square roots, rational upward rounding and exact integer subdivision are used. The [optional numerical check](crosscheck.py) uses NumPy and can be run with `python3 -I -B crosscheck.py`. It integrates the equations in vorticity form at two spatial and temporal resolutions and uses direct nonlinear transfer quadrature. It is only a sanity check.

[Minimax.lean](Minimax.lean) checks eight elementary algebraic statements. [The Lean report](lean-check.json) records the local versions and dependencies. Use `lake env lean Minimax.lean` with a matching Mathlib project and appropriate file path. The PDE arguments and the exact Python program have not been formally verified. The project catalogue lists expert review for PC-714. Specialist review is requested.

## Prior work and differences

* [Evan Schöpke, issue 84](https://github.com/OpenRSI-Foundation/physics-commons/issues/84) exhibits an instantaneous covariance obstruction for a layered example. [My issue 638](https://github.com/OpenRSI-Foundation/physics-commons/issues/638) treats layered histories with unbounded random amplitudes. The edge calculation here uses the layered reduction. The new question is the finite-time risk for a fixed sample energy and prescribed tensor.
* [My issue 640](https://github.com/OpenRSI-Foundation/physics-commons/issues/640) certifies a transfer of 3.0566% to 3.0576% for [one cyclic initial field](https://github.com/DTitovAI/physics-commons-research/blob/d2d585b9a8726e45b908bf4316f7a6f97346462d/pc-714-periodic-stresses/example.md). The integer Fourier projection in this package adapts [its program](https://github.com/DTitovAI/physics-commons-research/blob/d2d585b9a8726e45b908bf4316f7a6f97346462d/pc-714-periodic-stresses/verify.py). Here the transfer is optimized over all compatible initial amplitude distributions. The control of the infinite tail, interior extremum proof, matched fourth moments, risk bounds and explicit predictor are additional.
* [My issue 641](https://github.com/OpenRSI-Foundation/physics-commons/issues/641) concerns much broader spatially mixing laws under other hypotheses. No claim about singular data or nonuniqueness is needed here. [PC-6703, issue 373](https://github.com/OpenRSI-Foundation/physics-commons/issues/373) motivated looking for sharp worst-case bounds via two admissible distributions with identical observations. No neutrino transport assumptions enter this proof.
* For the statistical closure context see [Zambrano and Duraisamy](https://arxiv.org/abs/2511.00669) and [Foias, Rosa and Temam](https://arxiv.org/abs/1111.6257). For power series, approximate solutions and related methods see [Morosi, Pernici and Pizzocchero](https://arxiv.org/abs/1203.6865), [Morosi and Pizzocchero](https://arxiv.org/abs/1104.3832), [Fantuzzi and Goluskin](https://arxiv.org/abs/1907.10997) and [Silva](https://arxiv.org/abs/2609.16157). Silva studies regularity for families including cyclic shear, using residual bounds on reference trajectories. The minimax calculation here has a different objective, and the short-time analytic bound is derived here. This submission addresses a restricted prediction question. It makes no claim about uniqueness of the results in the literature or closure for general developed turbulence.
